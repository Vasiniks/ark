//! The backend boundary. Everything device-specific lives in this file:
//! adapter selection (Metal now, Vulkan for the RTX 5070 later) and the tuning
//! knobs (workgroup size, steps per submit). Kernels and host logic are
//! backend-agnostic WGSL / wgpu.

use anyhow::{anyhow, Result};

/// Device-specific tuning: the single place for hardware knobs.
#[derive(Clone, Debug)]
pub struct Tuning {
    /// Workgroup size of every kernel (64, 128 or 256).
    pub wg: u32,
    /// Steps encoded into one command buffer between host syncs.
    pub steps_per_submit: u32,
    /// Permute atom storage into cell order every this many steps (memory locality; 0 = never).
    pub reorder_every: u32,
    /// Use subgroup operations for the ledger reduction (if the adapter supports them).
    pub subgroups: bool,
}

impl Tuning {
    /// Defaults per device family. Apple values come from `ark-engine bench`
    /// on the M2 Pro (see README); the NVIDIA entry is an untested starting point.
    ///
    /// Environment overrides: ARK_WG, ARK_REORDER_EVERY, ARK_NO_SUBGROUPS=1.
    pub fn for_adapter(info: &wgpu::AdapterInfo, features: wgpu::Features) -> Tuning {
        let sg = features.contains(wgpu::Features::SUBGROUP);
        let mut t = match (info.backend, info.vendor) {
            (wgpu::Backend::Metal, _) => Tuning { wg: 128, steps_per_submit: 250, reorder_every: 200, subgroups: sg },
            (wgpu::Backend::Vulkan, 0x10de) => {
                Tuning { wg: 128, steps_per_submit: 250, reorder_every: 200, subgroups: sg }
            }
            _ => Tuning { wg: 128, steps_per_submit: 100, reorder_every: 200, subgroups: sg },
        };
        if let Some(wg) = std::env::var("ARK_WG").ok().and_then(|s| s.parse().ok()) {
            t.wg = wg;
        }
        if let Some(r) = std::env::var("ARK_REORDER_EVERY").ok().and_then(|s| s.parse().ok()) {
            t.reorder_every = r;
        }
        if std::env::var("ARK_NO_SUBGROUPS").is_ok() {
            t.subgroups = false;
        }
        t
    }
}

pub struct Gpu {
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
    pub info: wgpu::AdapterInfo,
    pub limits: wgpu::Limits,
    pub tuning: Tuning,
}

impl Gpu {
    /// Pick the high-performance adapter. `ARK_BACKEND=metal|vulkan` forces a backend.
    pub fn new() -> Result<Gpu> {
        let backends = match std::env::var("ARK_BACKEND").as_deref() {
            Ok("vulkan") => wgpu::Backends::VULKAN,
            Ok("metal") => wgpu::Backends::METAL,
            _ => wgpu::Backends::PRIMARY,
        };
        let mut desc = wgpu::InstanceDescriptor::new_without_display_handle();
        desc.backends = backends;
        let instance = wgpu::Instance::new(desc);
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: false,
            compatible_surface: None,
            ..Default::default()
        }))
        .map_err(|e| anyhow!("no GPU adapter: {e}"))?;
        let info = adapter.get_info();
        let limits = adapter.limits();
        let tuning = Tuning::for_adapter(&info, adapter.features());
        let features = if tuning.subgroups { wgpu::Features::SUBGROUP } else { wgpu::Features::empty() };
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("ark"),
            required_features: features,
            required_limits: limits.clone(),
            memory_hints: wgpu::MemoryHints::Performance,
            ..Default::default()
        }))
        .map_err(|e| anyhow!("request_device: {e}"))?;
        Ok(Gpu { device, queue, info, limits, tuning })
    }

    pub fn describe(&self) -> String {
        format!("{} ({:?}, {:?})", self.info.name, self.info.backend, self.info.device_type)
    }

    /// Full device identity for run records (ADR-0014: bit-exact replay holds per
    /// engine build, backend and device).
    pub fn device_string(&self) -> String {
        let i = &self.info;
        format!(
            "{} | backend {:?} | type {:?} | vendor 0x{:04x} device 0x{:04x} | driver '{}' '{}' | wgpu 30.0.1",
            i.name, i.backend, i.device_type, i.vendor, i.device, i.driver, i.driver_info
        )
    }
}
