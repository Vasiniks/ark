//! GPU simulation state and step loop (phase 1: motion only, bonds static).
//!
//! Per step, one compute pass runs (spec sections in engine.wgsl):
//!   k_move → k_scan_blocks → k_scan_top → k_scan_add → k_scatter → k_sort
//!   → k_forces → k_finish_step
//! Positions, forces and energies are ping-ponged between two buffers; the two
//! bind groups swap the "cur" and "new" roles, so many steps are recorded into
//! one command buffer without host involvement. The step counter lives on the
//! GPU (ctrl[0..2]) and is advanced by k_finish_step.

use crate::gpu::Gpu;
use crate::philox::{derive_key, unfix, PURPOSE_MOVE};
use crate::state::State;
use anyhow::{bail, Result};
use bytemuck::{Pod, Zeroable};
use std::sync::Arc;
use wgpu::util::DeviceExt;

pub const NQ: usize = 8;
pub const MAX_CLASSES: usize = 4;
pub const Q_R: usize = 4;
pub const Q_S: usize = 5;
pub const Q_U: usize = 6;
pub const Q_BAD: usize = 7;
const MAXK: usize = 8;
const MAX_VENTS: usize = 16;
const TABLE_LEN: usize = 208;
const TEST_IO_WORDS: usize = 1 << 16;

const SHADER: &str = include_str!("shaders/engine.wgsl");
const REDUCE_WG: &str = include_str!("shaders/reduce_workgroup.wgsl");
const REDUCE_SG: &str = include_str!("shaders/reduce_subgroup.wgsl");
const N_BINDINGS: u32 = 27;

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct Params {
    pub n: u32,
    pub nc: u32,
    pub ncell: u32,
    pub nvents: u32,
    pub key0: u32,
    pub key1: u32,
    pub integrator: u32,
    pub nblocks: u32,
    pub box_l: f32,
    pub half_l: f32,
    pub cell_size: f32,
    pub dt: f32,
    pub mu: f32,
    pub t0: f32,
    pub a_rep: f32,
    pub rc: f32,
    pub sigma: f32,
    pub ks: f32,
    pub r0: f32,
    pub hot_thr: f32,
    pub k: u32,
    pub nwg_atoms: u32,
    pub fin_off: u32,
    pub fin_n: u32,
    pub nclass: u32,
    pub pad0: u32,
    pub pad1: u32,
    pub pad2: u32,
}

/// Snapshot of the GPU ledger (§8, int64 fixed point, quantum 2^-32).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ledger {
    pub step: u64,
    pub q: [i64; NQ],
}

impl Ledger {
    pub fn q_class(&self, c: usize) -> f64 {
        unfix(self.q[c])
    }
    pub fn q_total_fix(&self) -> i64 {
        self.q[..MAX_CLASSES].iter().fold(0i64, |a, b| a.wrapping_add(*b))
    }
    pub fn r(&self) -> f64 {
        unfix(self.q[Q_R])
    }
    pub fn s(&self) -> f64 {
        unfix(self.q[Q_S])
    }
    pub fn u(&self) -> f64 {
        unfix(self.q[Q_U])
    }
    pub fn bad(&self) -> i64 {
        self.q[Q_BAD]
    }
    /// §8.3 booked U = U(0) + Q_total + R, in fixed point.
    pub fn u_booked_fix(&self, u0: i64) -> i64 {
        u0.wrapping_add(self.q_total_fix()).wrapping_add(self.q[Q_R])
    }
}

struct Pipes {
    mv: wgpu::ComputePipeline,
    bin: wgpu::ComputePipeline,
    scan_blocks: wgpu::ComputePipeline,
    scan_top: wgpu::ComputePipeline,
    scan_add: wgpu::ComputePipeline,
    scatter: wgpu::ComputePipeline,
    sort: wgpu::ComputePipeline,
    forces: wgpu::ComputePipeline,
    forces_init: wgpu::ComputePipeline,
    finish_step: wgpu::ComputePipeline,
    finish_init: wgpu::ComputePipeline,
    reduce: wgpu::ComputePipeline,
    reorder_gather: wgpu::ComputePipeline,
    reorder_bonds: wgpu::ComputePipeline,
    test_philox: wgpu::ComputePipeline,
    test_fix: wgpu::ComputePipeline,
}

pub struct GpuSim {
    pub gpu: Arc<Gpu>,
    pub wg: u32,
    /// Steps recorded per command buffer (from Tuning; may be overridden).
    pub steps_per_submit: u32,
    /// Permute storage slots into cell order every this many steps (0 = never).
    pub reorder_every: u32,
    /// Whether the ledger reduction uses subgroup operations.
    pub subgroups: bool,
    /// Max workgroups per dispatch dimension; larger dispatches are split 2-D
    /// (adapter limit, ≤ 65535; lowered only by tests to exercise the 2-D path).
    pub max_wg_dim: u32,
    steps_since_reorder: u64,
    pub params: Params,
    pub nwg_atoms: u32,
    pub nblocks: u32,
    pos: [wgpu::Buffer; 2],
    f: [wgpu::Buffer; 2],
    e: [wgpu::Buffer; 2],
    params_buf: wgpu::Buffer,
    ledger_buf: wgpu::Buffer,
    ctrl_buf: wgpu::Buffer,
    test_io: wgpu::Buffer,
    types_buf: wgpu::Buffer,
    bonds_buf: wgpu::Buffer,
    id_buf: wgpu::Buffer,
    tmp_bonds: wgpu::Buffer,
    tmp_types: wgpu::Buffer,
    tmp_id: wgpu::Buffer,
    staging: wgpu::Buffer,
    bg: [wgpu::BindGroup; 2],
    pipes: Pipes,
    /// Bind group used by the next step; the current state is in pos[parity].
    parity: usize,
    /// Host mirror of the GPU step counter.
    pub step: u64,
    /// U at initialisation, fixed point (§8.3 reference).
    pub u0_fix: i64,
}

fn storage(dev: &wgpu::Device, label: &str, size: usize) -> wgpu::Buffer {
    dev.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size: size.max(16).next_multiple_of(16) as u64,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    })
}

fn storage_init(dev: &wgpu::Device, label: &str, data: &[u8]) -> wgpu::Buffer {
    let mut v = data.to_vec();
    v.resize(data.len().max(16).next_multiple_of(16), 0);
    dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some(label),
        contents: &v,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
    })
}

/// Cells per axis: floor(L / cut) with cut = max(r_c, r_react, r_cat), < 3 → 1 (oracle world.py).
pub fn n_cells_for(l: f64, cut: f64) -> u32 {
    let nc = (l / cut).floor() as u32;
    if nc >= 3 {
        nc
    } else {
        1
    }
}

impl GpuSim {
    pub fn new(gpu: Arc<Gpu>, st: &State, wg: Option<u32>) -> Result<GpuSim> {
        let sg = gpu.tuning.subgroups;
        Self::new_with(gpu, st, wg, sg)
    }

    /// As `new`, choosing the reduction path (subgroups only if the device has them).
    pub fn new_with(gpu: Arc<Gpu>, st: &State, wg: Option<u32>, subgroups: bool) -> Result<GpuSim> {
        let wg = wg.unwrap_or(gpu.tuning.wg);
        if !matches!(wg, 32 | 64 | 128 | 256) {
            bail!("workgroup size {wg} not supported (32, 64, 128, 256)");
        }
        let m = &st.meta;
        let ph = &m.physics;
        let n = m.n as u32;
        let l = m.l;
        if (l as f32) as f64 != l {
            bail!("box L = {l} is not an f32 value; re-export with engine/tools/export_oracle_state.py");
        }
        let cut = ph.r_c.max(ph.r_react).max(ph.r_cat);
        if l < 2.0 * cut {
            bail!("box L={l} too small for minimum image with cut-off {cut}");
        }
        let nc = n_cells_for(l, cut);
        let ncell = nc * nc;
        if m.class_t.len() > MAX_CLASSES {
            bail!("{} bath classes > {MAX_CLASSES} supported", m.class_t.len());
        }
        if m.vents.len() > MAX_VENTS {
            bail!("more than {MAX_VENTS} vents");
        }
        let integrator = match m.integrator.as_str() {
            "lm" => 1,
            "euler" => 0,
            s => bail!("unknown integrator {s}"),
        };
        let key = derive_key(m.run_seed, PURPOSE_MOVE);
        if key != m.move_key {
            bail!("MOVE key mismatch: engine {key:?} vs export {:?}", m.move_key);
        }
        let nwg_atoms = n.div_ceil(wg);
        let nblocks = ncell.div_ceil(wg);
        // two-level ledger reduction when there are more partials than one workgroup
        let (fin_off, fin_n) = if nwg_atoms > wg { (nwg_atoms * NQ as u32, nwg_atoms.div_ceil(wg)) } else { (0, nwg_atoms) };
        let params = Params {
            n,
            nc,
            ncell,
            nvents: m.vents.len() as u32,
            key0: key[0],
            key1: key[1],
            integrator,
            nblocks,
            box_l: l as f32,
            half_l: (0.5 * l) as f32,
            cell_size: (l / nc as f64) as f32,
            dt: ph.dt as f32,
            mu: ph.mu as f32,
            t0: ph.t0 as f32,
            a_rep: ph.a as f32,
            rc: ph.r_c as f32,
            sigma: ph.sigma as f32,
            ks: ph.k_s as f32,
            r0: ph.r0 as f32,
            hot_thr: ph.hot_threshold as f32,
            k: m.k as u32,
            nwg_atoms,
            fin_off,
            fin_n,
            nclass: m.class_t.len() as u32,
            pad0: 0,
            pad1: 0,
            pad2: 0,
        };
        let mut tables = vec![0f32; TABLE_LEN];
        for a in 0..m.k {
            for b in 0..m.k {
                tables[a * MAXK + b] = m.eps[a][b] as f32;
                tables[64 + a * MAXK + b] = m.b[a][b] as f32;
            }
        }
        for (v, row) in m.vents.iter().enumerate() {
            for c in 0..4 {
                tables[128 + 4 * v + c] = row[c] as f32;
            }
            tables[192 + v] = m.vent_class[v] as f32;
        }

        let dev = &gpu.device;
        let nu = n as usize;
        let pos32: Vec<f32> = st.pos.iter().flat_map(|p| [p[0] as f32, p[1] as f32]).collect();
        for (k, p) in pos32.iter().enumerate() {
            if !(*p >= 0.0 && *p < l as f32) || (*p as f64) != st.pos[k / 2][k % 2] {
                bail!("position {k} is not an f32 value in [0, L)");
            }
        }
        let bonds_flat: Vec<i32> = st.bonds.iter().flat_map(|r| *r).collect();
        let pos = [storage(dev, "pos_a", nu * 8), storage_init(dev, "pos_b", bytemuck::cast_slice(&pos32))];
        let f = [storage(dev, "f_a", nu * 8), storage(dev, "f_b", nu * 8)];
        let e = [storage(dev, "e_a", nu * 4), storage(dev, "e_b", nu * 4)];
        let types = storage_init(dev, "types", bytemuck::cast_slice(&st.types));
        let bonds = storage_init(dev, "bonds", bytemuck::cast_slice(&bonds_flat));
        let tables_buf = storage_init(dev, "tables", bytemuck::cast_slice(&tables));
        let cell_of = storage(dev, "cell_of", nu * 4);
        let cell_cnt = storage(dev, "cell_cnt", ncell as usize * 4);
        let cell_start = storage(dev, "cell_start", (ncell as usize + 1) * 4);
        let block_sum = storage(dev, "block_sum", nblocks as usize * 4);
        let cell_atoms = storage(dev, "cell_atoms", nu * 4);
        let sorted = storage(dev, "sorted", nu * 16);
        let aux = storage(dev, "aux", nu * 8);
        let partials = storage(dev, "partials", (fin_off as usize + fin_n as usize * NQ) * 8 + nwg_atoms as usize * NQ * 8);
        let ledger_buf = storage(dev, "ledger", NQ * 8);
        let ctrl = [(m.step & 0xffff_ffff) as u32, (m.step >> 32) as u32, 0, 0];
        let ctrl_buf = storage_init(dev, "ctrl", bytemuck::cast_slice(&ctrl));
        let test_io = storage(dev, "test_io", TEST_IO_WORDS * 4);
        // storage slot s holds atom id[s]; initially the identity
        let ids: Vec<u32> = (0..n).collect();
        let id_buf = storage_init(dev, "id", bytemuck::cast_slice(&ids));
        let bslot = storage_init(dev, "bslot", bytemuck::cast_slice(&bonds_flat));
        let tmp_bonds = storage(dev, "tmp_bonds", nu * 16);
        let tmp_types = storage(dev, "tmp_types", nu * 4);
        let tmp_id = storage(dev, "tmp_id", nu * 4);
        let slot_of = storage(dev, "slot_of", nu * 4);
        let params_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("params"),
            contents: bytemuck::bytes_of(&params),
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });
        let staging = dev.create_buffer(&wgpu::BufferDescriptor {
            label: Some("staging"),
            size: (nu * 8).max(TEST_IO_WORDS * 4).next_multiple_of(16) as u64,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });

        // ---- layout: binding 0 uniform, 1..N_BINDINGS-1 read_write storage
        let mut entries = vec![wgpu::BindGroupLayoutEntry {
            binding: 0,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer {
                ty: wgpu::BufferBindingType::Uniform,
                has_dynamic_offset: false,
                min_binding_size: None,
            },
            count: None,
        }];
        for b in 1..N_BINDINGS {
            entries.push(wgpu::BindGroupLayoutEntry {
                binding: b,
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Storage { read_only: false },
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            });
        }
        let bgl = dev.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("ark"), entries: &entries });
        let mk_bg = |p: usize| {
            let q = 1 - p;
            let list: [&wgpu::Buffer; N_BINDINGS as usize] = [
                &params_buf, &pos[p], &pos[q], &f[p], &f[q], &e[p], &e[q], &types, &bonds, &tables_buf, &cell_of,
                &cell_cnt, &cell_start, &block_sum, &cell_atoms, &sorted, &aux, &partials, &ledger_buf, &ctrl_buf,
                &test_io, &id_buf, &bslot, &tmp_bonds, &tmp_types, &tmp_id, &slot_of,
            ];
            let ents: Vec<wgpu::BindGroupEntry> = list
                .iter()
                .enumerate()
                .map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32, resource: b.as_entire_binding() })
                .collect();
            dev.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("ark"), layout: &bgl, entries: &ents })
        };
        let bg = [mk_bg(0), mk_bg(1)];

        let subgroups = subgroups && gpu.tuning.subgroups;
        let src = SHADER.replace("{{WG}}", &wg.to_string());
        let src = if subgroups {
            src.replace("{{SG_ENABLE}}", "// subgroup ops gated by Features::SUBGROUP (naga 30 rejects `enable subgroups;`)")
                .replace("{{SG_PARAM}}", ", @builtin(subgroup_invocation_id) sg_inv: u32")
                .replace("{{SG_ARG}}", "sg_inv")
                .replace("{{REDUCE_AND_STORE}}", REDUCE_SG)
        } else {
            src.replace("{{SG_ENABLE}}", "")
                .replace("{{SG_PARAM}}", "")
                .replace("{{SG_ARG}}", "0u")
                .replace("{{REDUCE_AND_STORE}}", REDUCE_WG)
        };
        let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("engine.wgsl"),
            source: wgpu::ShaderSource::Wgsl(src.into()),
        });
        let pl = dev.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("ark"),
            bind_group_layouts: &[Some(&bgl)],
            immediate_size: 0,
        });
        let mk = |ep: &str| {
            dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(ep),
                layout: Some(&pl),
                module: &module,
                entry_point: Some(ep),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let pipes = Pipes {
            mv: mk("k_move"),
            bin: mk("k_bin"),
            scan_blocks: mk("k_scan_blocks"),
            scan_top: mk("k_scan_top"),
            scan_add: mk("k_scan_add"),
            scatter: mk("k_scatter"),
            sort: mk("k_sort"),
            forces: mk("k_forces"),
            forces_init: mk("k_forces_init"),
            finish_step: mk("k_finish_step"),
            finish_init: mk("k_finish_init"),
            reduce: mk("k_reduce_partials"),
            reorder_gather: mk("k_reorder_gather"),
            reorder_bonds: mk("k_reorder_bonds"),
            test_philox: mk("k_test_philox"),
            test_fix: mk("k_test_fix"),
        };

        let mut sim = GpuSim {
            gpu: gpu.clone(),
            wg,
            steps_per_submit: gpu.tuning.steps_per_submit,
            reorder_every: gpu.tuning.reorder_every,
            subgroups,
            max_wg_dim: gpu.limits.max_compute_workgroups_per_dimension.min(65535),
            steps_since_reorder: 0,
            params,
            nwg_atoms,
            nblocks,
            pos,
            f,
            e,
            params_buf,
            ledger_buf,
            ctrl_buf,
            test_io,
            types_buf: types,
            bonds_buf: bonds,
            id_buf,
            tmp_bonds,
            tmp_types,
            tmp_id,
            staging,
            bg,
            pipes,
            parity: 0,
            step: m.step,
            u0_fix: 0,
        };
        sim.initialise();
        if sim.reorder_every > 0 {
            sim.reorder();
        }
        let led = sim.read_ledger()?;
        if led.bad() != 0 {
            bail!("non-finite initial forces/energies ({} values)", led.bad());
        }
        sim.u0_fix = led.q[Q_U];
        Ok(sim)
    }

    fn dims(&self, nwg: u32) -> (u32, u32) {
        let max = self.max_wg_dim.max(1);
        if nwg <= max {
            (nwg.max(1), 1)
        } else {
            (max, nwg.div_ceil(max))
        }
    }

    fn dispatch(&self, pass: &mut wgpu::ComputePass, pipe: &wgpu::ComputePipeline, nwg: u32) {
        let (x, y) = self.dims(nwg);
        pass.set_pipeline(pipe);
        pass.dispatch_workgroups(x, y, 1);
    }

    fn encode_cells(&self, pass: &mut wgpu::ComputePass) {
        let p = &self.pipes;
        self.dispatch(pass, &p.scan_blocks, self.nblocks);
        self.dispatch(pass, &p.scan_top, 1);
        self.dispatch(pass, &p.scan_add, self.nblocks);
        self.dispatch(pass, &p.scatter, self.nwg_atoms);
        self.dispatch(pass, &p.sort, self.nblocks);
    }

    fn encode_finish(&self, pass: &mut wgpu::ComputePass, init: bool) {
        if self.params.fin_off > 0 {
            self.dispatch(pass, &self.pipes.reduce, self.params.fin_n);
        }
        self.dispatch(pass, if init { &self.pipes.finish_init } else { &self.pipes.finish_step }, 1);
    }

    /// Cell list + forces + U for the uploaded positions (state starts in pos[1]).
    fn initialise(&mut self) {
        let dev = &self.gpu.device;
        let mut enc = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("init") });
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("init"), timestamp_writes: None });
            pass.set_bind_group(0, &self.bg[0], &[]);
            self.dispatch(&mut pass, &self.pipes.bin, self.nwg_atoms);
            self.encode_cells(&mut pass);
            self.dispatch(&mut pass, &self.pipes.forces_init, self.nwg_atoms);
            self.encode_finish(&mut pass, true);
        }
        self.gpu.queue.submit([enc.finish()]);
        self.parity = 1;
    }

    /// Advance `nsteps` steps; records up to `steps_per_submit` steps per command
    /// buffer. Does not wait for completion.
    pub fn advance(&mut self, nsteps: u64) {
        let chunk = self.steps_per_submit.max(1) as u64;
        let mut left = nsteps;
        while left > 0 {
            let mut k = left.min(chunk);
            if self.reorder_every > 0 {
                k = k.min((self.reorder_every as u64).saturating_sub(self.steps_since_reorder).max(1));
            }
            let mut enc = self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("steps") });
            {
                let mut pass =
                    enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("steps"), timestamp_writes: None });
                for _ in 0..k {
                    pass.set_bind_group(0, &self.bg[self.parity], &[]);
                    self.dispatch(&mut pass, &self.pipes.mv, self.nwg_atoms);
                    self.encode_cells(&mut pass);
                    self.dispatch(&mut pass, &self.pipes.forces, self.nwg_atoms);
                    self.encode_finish(&mut pass, false);
                    self.parity ^= 1;
                }
            }
            self.gpu.queue.submit([enc.finish()]);
            let _ = self.gpu.device.poll(wgpu::PollType::Poll);
            left -= k;
            self.step += k;
            self.steps_since_reorder += k;
            if self.reorder_every > 0 && self.steps_since_reorder >= self.reorder_every as u64 {
                self.reorder();
            }
        }
    }

    /// Permute storage slots into the current cell order (sorted by cell, then atom id).
    /// Pure data movement: the physics is keyed by atom id, so results are unchanged.
    pub fn reorder(&mut self) {
        let n = self.params.n as u64;
        let dev = &self.gpu.device;
        let mut enc = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("reorder") });
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("gather"), timestamp_writes: None });
            pass.set_bind_group(0, &self.bg[self.parity], &[]);
            self.dispatch(&mut pass, &self.pipes.reorder_gather, self.nwg_atoms);
        }
        enc.copy_buffer_to_buffer(&self.tmp_types, 0, &self.types_buf, 0, n * 4);
        enc.copy_buffer_to_buffer(&self.tmp_bonds, 0, &self.bonds_buf, 0, n * 16);
        enc.copy_buffer_to_buffer(&self.tmp_id, 0, &self.id_buf, 0, n * 4);
        self.parity ^= 1;
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("bslot"), timestamp_writes: None });
            pass.set_bind_group(0, &self.bg[self.parity], &[]);
            self.dispatch(&mut pass, &self.pipes.reorder_bonds, self.nwg_atoms);
        }
        self.gpu.queue.submit([enc.finish()]);
        self.steps_since_reorder = 0;
    }

    /// Atom id of every storage slot.
    fn read_ids(&self) -> Vec<u32> {
        let b = self.read_bytes(&self.id_buf, self.params.n as u64 * 4);
        bytemuck::cast_slice::<u8, u32>(&b).to_vec()
    }

    fn by_id<T: Copy + Default>(&self, by_slot: &[T]) -> Vec<T> {
        let ids = self.read_ids();
        let mut out = vec![T::default(); by_slot.len()];
        for (s, &a) in ids.iter().enumerate() {
            out[a as usize] = by_slot[s];
        }
        out
    }

    /// Block until all submitted work is done.
    pub fn sync(&self) {
        let _ = self.gpu.device.poll(wgpu::PollType::wait_indefinitely());
    }

    fn read_bytes(&self, src: &wgpu::Buffer, size: u64) -> Vec<u8> {
        let dev = &self.gpu.device;
        let mut enc = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("readback") });
        enc.copy_buffer_to_buffer(src, 0, &self.staging, 0, size);
        self.gpu.queue.submit([enc.finish()]);
        let slice = self.staging.slice(0..size);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("map failed"));
        let _ = dev.poll(wgpu::PollType::wait_indefinitely());
        let out = slice.get_mapped_range().expect("mapped range").to_vec();
        self.staging.unmap();
        out
    }

    pub fn read_ledger(&self) -> Result<Ledger> {
        let lb = self.read_bytes(&self.ledger_buf, (NQ * 8) as u64);
        let cb = self.read_bytes(&self.ctrl_buf, 16);
        let words: &[u32] = bytemuck::cast_slice(&lb);
        let mut q = [0i64; NQ];
        for (k, v) in q.iter_mut().enumerate() {
            *v = ((words[2 * k + 1] as u64) << 32 | words[2 * k] as u64) as i64;
        }
        let c: &[u32] = bytemuck::cast_slice(&cb);
        let step = (c[1] as u64) << 32 | c[0] as u64;
        if step != self.step {
            bail!("GPU step counter {step} != host {}", self.step);
        }
        Ok(Ledger { step, q })
    }

    /// Current positions, indexed by atom id.
    pub fn read_positions(&self) -> Vec<[f32; 2]> {
        let b = self.read_bytes(&self.pos[self.parity], self.params.n as u64 * 8);
        self.by_id(bytemuck::cast_slice::<u8, [f32; 2]>(&b))
    }

    /// Forces and per-atom half energies at the current positions, indexed by atom id.
    pub fn read_forces(&self) -> (Vec<[f32; 2]>, Vec<f32>) {
        let fb = self.read_bytes(&self.f[self.parity], self.params.n as u64 * 8);
        let eb = self.read_bytes(&self.e[self.parity], self.params.n as u64 * 4);
        (self.by_id(bytemuck::cast_slice::<u8, [f32; 2]>(&fb)), self.by_id(bytemuck::cast_slice::<u8, f32>(&eb)))
    }

    fn run_test_kernel(&self, pipe: &wgpu::ComputePipeline, n: u32, input: &[u32], out_words: usize) -> Vec<u32> {
        let mut p = self.params;
        p.n = n;
        self.gpu.queue.write_buffer(&self.params_buf, 0, bytemuck::bytes_of(&p));
        self.gpu.queue.write_buffer(&self.test_io, 0, bytemuck::cast_slice(input));
        let mut enc = self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("test") });
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("test"), timestamp_writes: None });
            pass.set_bind_group(0, &self.bg[0], &[]);
            self.dispatch(&mut pass, pipe, n.div_ceil(self.wg));
        }
        self.gpu.queue.submit([enc.finish()]);
        let b = self.read_bytes(&self.test_io, ((input.len() + out_words) * 4) as u64);
        self.gpu.queue.write_buffer(&self.params_buf, 0, bytemuck::bytes_of(&self.params));
        bytemuck::cast_slice::<u8, u32>(&b)[input.len()..].to_vec()
    }

    /// Per-kernel timing: `reps` back-to-back dispatches of one kernel per submit.
    /// Diagnostic only — repeated binning/scatter corrupt the cell list, so the
    /// simulation must be discarded afterwards.
    pub fn profile(&mut self, reps: u32) -> Vec<(&'static str, f64)> {
        let p = &self.pipes;
        let stages: [(&'static str, &wgpu::ComputePipeline, u32); 9] = [
            ("forces", &p.forces, self.nwg_atoms),
            ("sort", &p.sort, self.nblocks),
            ("scan_blocks", &p.scan_blocks, self.nblocks),
            ("scan_top", &p.scan_top, 1),
            ("scan_add", &p.scan_add, self.nblocks),
            ("reduce", &p.reduce, self.params.fin_n),
            ("finish", &p.finish_step, 1),
            ("move", &p.mv, self.nwg_atoms),
            ("scatter", &p.scatter, self.nwg_atoms),
        ];
        let mut out = vec![];
        self.sync();
        for (name, pipe, nwg) in stages {
            let t = std::time::Instant::now();
            let mut enc = self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("prof") });
            {
                let mut pass =
                    enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("prof"), timestamp_writes: None });
                pass.set_bind_group(0, &self.bg[self.parity], &[]);
                for _ in 0..reps {
                    self.dispatch(&mut pass, pipe, nwg);
                }
            }
            self.gpu.queue.submit([enc.finish()]);
            self.sync();
            out.push((name, t.elapsed().as_secs_f64() * 1e6 / reps as f64));
        }
        out
    }

    /// GPU Philox: for each (key, counter) returns (4 words, u24(w0), u24(w2), normal0, normal1).
    pub fn gpu_philox(&self, items: &[([u32; 2], [u32; 4])]) -> Vec<([u32; 4], [f32; 2], [f32; 2])> {
        assert!(items.len() * 14 <= TEST_IO_WORDS);
        let input: Vec<u32> = items.iter().flat_map(|(k, c)| [k[0], k[1], c[0], c[1], c[2], c[3]]).collect();
        let out = self.run_test_kernel(&self.pipes.test_philox, items.len() as u32, &input, items.len() * 8);
        out.chunks_exact(8)
            .map(|w| {
                (
                    [w[0], w[1], w[2], w[3]],
                    [f32::from_bits(w[4]), f32::from_bits(w[5])],
                    [f32::from_bits(w[6]), f32::from_bits(w[7])],
                )
            })
            .collect()
    }

    /// GPU fixed-point conversion: (int64 value, bad flag) per input.
    pub fn gpu_fix(&self, xs: &[f32]) -> Vec<(i64, bool)> {
        assert!(xs.len() * 4 <= TEST_IO_WORDS);
        let input: Vec<u32> = xs.iter().map(|x| x.to_bits()).collect();
        let out = self.run_test_kernel(&self.pipes.test_fix, xs.len() as u32, &input, xs.len() * 3);
        out.chunks_exact(3).map(|w| ((((w[1] as u64) << 32) | w[0] as u64) as i64, w[2] != 0)).collect()
    }
}
