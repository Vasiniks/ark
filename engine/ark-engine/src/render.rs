//! Frame rendering for samples (observation only; never writes state).
//!
//! Same look as oracle/ark_oracle/render.py: white background, vents as a faint warm
//! tint (with periodic images), bonds as grey lines (minimum image), atoms as dots
//! coloured by type with the same fixed palette (Okabe–Ito plus two). PNG frames are
//! written from a CPU readback; `write_mp4` calls ffmpeg when it is on PATH.

use anyhow::{Context, Result};
use std::path::{Path, PathBuf};

pub const PALETTE: [[u8; 3]; 8] = [
    [0, 114, 178],
    [230, 159, 0],
    [0, 158, 115],
    [204, 121, 167],
    [86, 180, 233],
    [213, 94, 0],
    [240, 228, 66],
    [90, 90, 90],
];
const BOND: [u8; 3] = [110, 110, 110];
const VENT: [u8; 3] = [255, 228, 205];

pub struct Canvas {
    pub w: usize,
    pub h: usize,
    pub px: Vec<u8>,
}

impl Canvas {
    pub fn new(w: usize, h: usize) -> Canvas {
        Canvas { w, h, px: vec![255; w * h * 3] }
    }

    fn put(&mut self, x: i64, y: i64, c: [u8; 3]) {
        if x >= 0 && y >= 0 && (x as usize) < self.w && (y as usize) < self.h {
            let o = (y as usize * self.w + x as usize) * 3;
            self.px[o..o + 3].copy_from_slice(&c);
        }
    }

    /// Filled disc (pixel centres within radius).
    pub fn disc(&mut self, cx: f64, cy: f64, r: f64, c: [u8; 3]) {
        let (x0, x1) = ((cx - r).floor() as i64, (cx + r).ceil() as i64);
        let (y0, y1) = ((cy - r).floor() as i64, (cy + r).ceil() as i64);
        for y in y0..=y1 {
            for x in x0..=x1 {
                let dx = x as f64 + 0.5 - cx;
                let dy = y as f64 + 0.5 - cy;
                if dx * dx + dy * dy <= r * r {
                    self.put(x, y, c);
                }
            }
        }
    }

    /// Line of the given width (stamped discs along the segment).
    pub fn line(&mut self, x0: f64, y0: f64, x1: f64, y1: f64, width: f64, c: [u8; 3]) {
        let len = ((x1 - x0).powi(2) + (y1 - y0).powi(2)).sqrt();
        let n = (len * 2.0).ceil().max(1.0) as usize;
        let r = (0.5 * width).max(0.5);
        for k in 0..=n {
            let t = k as f64 / n as f64;
            self.disc(x0 + t * (x1 - x0), y0 + t * (y1 - y0), r, c);
        }
    }

    pub fn write_png(&self, path: &Path) -> Result<()> {
        let f = std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?;
        let mut enc = png::Encoder::new(std::io::BufWriter::new(f), self.w as u32, self.h as u32);
        enc.set_color(png::ColorType::Rgb);
        enc.set_depth(png::BitDepth::Eight);
        let mut wr = enc.write_header()?;
        wr.write_image_data(&self.px)?;
        Ok(())
    }
}

/// One frame: positions (box units), types, bond table, vents (x, y, R, T).
pub fn draw_frame(pos: &[[f32; 2]], types: &[u32], bonds: &[[i32; 4]], l: f64, vents: &[[f64; 4]], size: usize) -> Canvas {
    let s = size as f64 / l;
    let mut cv = Canvas::new(size, size);
    let sz = size as f64;
    for v in vents {
        let (cx, cy, r) = (v[0] * s, v[1] * s, v[2] * s);
        for ox in [-sz, 0.0, sz] {
            for oy in [-sz, 0.0, sz] {
                cv.disc(cx + ox, cy + oy, r, VENT);
            }
        }
    }
    let bw = (s * 0.15).floor().max(1.0);
    for (i, row) in bonds.iter().enumerate() {
        for &j in row {
            if j < 0 {
                break;
            }
            let j = j as usize;
            if j <= i {
                continue;
            }
            let mut dx = pos[j][0] as f64 - pos[i][0] as f64;
            let mut dy = pos[j][1] as f64 - pos[i][1] as f64;
            dx -= l * (dx / l).round();
            dy -= l * (dy / l).round();
            let (x0, y0) = (pos[i][0] as f64 * s, pos[i][1] as f64 * s);
            cv.line(x0, y0, x0 + dx * s, y0 + dy * s, bw, BOND);
        }
    }
    let rad = (0.42 * s).max(1.5);
    for (p, &t) in pos.iter().zip(types) {
        cv.disc(p[0] as f64 * s, p[1] as f64 * s, rad, PALETTE[t as usize % PALETTE.len()]);
    }
    cv
}

pub fn frame_path(dir: &Path, k: usize) -> PathBuf {
    dir.join(format!("frame_{k:06}.png"))
}

/// mp4 from frames/frame_%06d.png via ffmpeg (None if ffmpeg is missing or fails).
pub fn write_mp4(frames_dir: &Path, out: &Path, fps: u32) -> Option<PathBuf> {
    let ok = std::process::Command::new("ffmpeg")
        .args(["-y", "-loglevel", "error", "-framerate", &fps.to_string(), "-i"])
        .arg(frames_dir.join("frame_%06d.png"))
        .args(["-c:v", "libx264", "-crf", "28", "-pix_fmt", "yuv420p", "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2"])
        .arg(out)
        .status()
        .map(|s| s.success())
        .unwrap_or(false);
    ok.then(|| out.to_path_buf())
}
