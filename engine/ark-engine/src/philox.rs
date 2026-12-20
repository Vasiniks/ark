//! §10.1 counter-based randomness (CPU mirror of the WGSL kernels and of
//! oracle/ark_oracle/rng.py), plus the §10.4 int64 fixed-point conversion.
//!
//! Contract (identical to the oracle):
//! * Philox4x32-10 (Random123). Key = (seed & 0xffffffff, (seed >> 32) ^ purpose).
//! * Counter = (step, index, extra, 0).
//! * u24(w) = (w >> 8) · 2^-24 (float32 engines); u53(w0, w1) for float64 (oracle).
//! * Normals: Box–Muller, u1 from words (0[,1]), u2 from words (2[,3]).

pub const PURPOSE_CHEM: u32 = 1;
pub const PURPOSE_INIT: u32 = 2;
pub const PURPOSE_MOVE: u32 = 3;
pub const PURPOSE_ORDER: u32 = 4;
pub const PURPOSE_PROPOSE: u32 = 5;
pub const PURPOSE_KIND: u32 = 6;
pub const PURPOSE_PICK1: u32 = 7;
pub const PURPOSE_PICK2: u32 = 8;
pub const PURPOSE_ACCEPT: u32 = 9;
// §6.7 excitation channel (spec v0.3-draft, ADR-0022); keyed by the run seed. Id 10 (BEND) is never reused.
pub const PURPOSE_XORDER: u32 = 11;
pub const PURPOSE_XPROPOSE: u32 = 12;
pub const PURPOSE_XKIND: u32 = 13;
pub const PURPOSE_XPICK: u32 = 14;
pub const PURPOSE_XACCEPT: u32 = 15;

const M0: u32 = 0xD251_1F53;
const M1: u32 = 0xCD9E_8D57;
const W0: u32 = 0x9E37_79B9;
const W1: u32 = 0xBB67_AE85;

#[inline]
fn mulhilo(a: u32, b: u32) -> (u32, u32) {
    let p = (a as u64) * (b as u64);
    ((p >> 32) as u32, p as u32)
}

/// Random123 Philox4x32 with 10 rounds.
pub fn philox4x32_10(ctr: [u32; 4], key: [u32; 2]) -> [u32; 4] {
    let mut c = ctr;
    let mut k = key;
    for _ in 0..10 {
        let (hi0, lo0) = mulhilo(M0, c[0]);
        let (hi1, lo1) = mulhilo(M1, c[2]);
        c = [hi1 ^ c[1] ^ k[0], lo1, hi0 ^ c[3] ^ k[1], lo0];
        k = [k[0].wrapping_add(W0), k[1].wrapping_add(W1)];
    }
    c
}

/// §3.6 (spec v0.3-draft, ADR-0022 review R2) Track B excitation energies: E*_t = lo + (hi − lo)·u53(w0, w1)
/// with w = Philox(counter (4, t, 0, 0), key (chem_seed, CHEM)); the oracle's
/// chemistry.Chemistry.draw_excitation, bit for bit (float64).
pub fn estar_track_b(chem_seed: u64, k: usize, lo: f64, hi: f64) -> Vec<f64> {
    let key = derive_key(chem_seed, PURPOSE_CHEM);
    (0..k)
        .map(|t| {
            let w = philox4x32_10([4, t as u32, 0, 0], key);
            let u = ((w[0] >> 5) as f64 * 67108864.0 + (w[1] >> 6) as f64) * (1.0 / 9007199254740992.0);
            lo + (hi - lo) * u
        })
        .collect()
}

/// §3.1 addition (spec v0.4-draft, ADR-0023) Track B kinetic angles: χ_t = 2π·u53(w0, w1) with
/// w = Philox(counter (5, t, 0, 0), key (chem_seed, CHEM)); the oracle's
/// chemistry.Chemistry.draw_kinetic_angles, bit for bit (float64, 2π = 6.283185307179586).
pub fn chi_track_b(chem_seed: u64, k: usize) -> Vec<f64> {
    let key = derive_key(chem_seed, PURPOSE_CHEM);
    (0..k)
        .map(|t| {
            let w = philox4x32_10([5, t as u32, 0, 0], key);
            let u = ((w[0] >> 5) as f64 * 67108864.0 + (w[1] >> 6) as f64) * (1.0 / 9007199254740992.0);
            6.283185307179586 * u
        })
        .collect()
}

/// §3.7 (spec v0.4-draft, ADR-0023) lock table from kinetic angles: ΔG_ab = G1·max(0, cos(χ_a + χ_b))^n_cat
/// (float64). Bit-symmetric (χ_a + χ_b is one commutative IEEE addition). Used only when an export carries
/// no ΔG table; cos/pow come from the platform libm, so the values may differ from numpy's in the last
/// ulp (an export's own table, the oracle's, is preferred).
pub fn lock_table_from_chi(chi: &[f64], g1: f64, n_cat: i32) -> Vec<Vec<f64>> {
    chi.iter()
        .map(|&a| chi.iter().map(|&b| g1 * (a + b).cos().max(0.0).powf(n_cat as f64)).collect())
        .collect()
}

/// §10.1 key derivation.
pub fn derive_key(seed: u64, purpose: u32) -> [u32; 2] {
    [(seed & 0xffff_ffff) as u32, ((seed >> 32) as u32) ^ purpose]
}

pub fn u24(w: u32) -> f32 {
    (w >> 8) as f32 * (1.0 / 16_777_216.0)
}

pub fn u53(w0: u32, w1: u32) -> f64 {
    (((w0 >> 5) as f64) * 67_108_864.0 + ((w1 >> 6) as f64)) * (1.0 / 9_007_199_254_740_992.0)
}

/// Oracle normals (float64, u53).
pub fn normals2_f64(key: [u32; 2], c0: u32, c1: u32, c2: u32) -> (f64, f64) {
    let w = philox4x32_10([c0, c1, c2, 0], key);
    let a = u53(w[0], w[1]);
    let b = u53(w[2], w[3]);
    let rad = (-2.0 * (1.0 - a).ln()).sqrt();
    let th = std::f64::consts::TAU * b;
    (rad * th.cos(), rad * th.sin())
}

/// Engine normals (float32, u24) — what the WGSL kernel computes, up to the
/// GPU's log/sin/cos precision.
pub fn normals2_f32(key: [u32; 2], c0: u32, c1: u32, c2: u32) -> (f32, f32) {
    let w = philox4x32_10([c0, c1, c2, 0], key);
    let a = u24(w[0]);
    let b = u24(w[2]);
    let rad = (-2.0f32 * (1.0f32 - a).ln()).sqrt();
    let th = std::f32::consts::TAU * b;
    (rad * th.cos(), rad * th.sin())
}

/// §10.4 fixed point: quantum 2^-32 k_BT0.
pub const FIX_SCALE: f64 = 4_294_967_296.0;

/// trunc(x · 2^32) as int64 — bit-identical to the WGSL `fix`. None if x is not
/// finite or |x| ≥ 2^31 (the kernel counts those in the BAD ledger slot).
pub fn fix(x: f32) -> Option<i64> {
    if !x.is_finite() {
        return None;
    }
    let v = (x as f64) * FIX_SCALE;
    if v.abs() >= 9.223_372_036_854_775_807e18 {
        return None;
    }
    let bits = x.to_bits();
    let e = ((bits >> 23) & 0xff) as i32;
    if e == 0 {
        return Some(0); // subnormals flush to 0, as in the kernel
    }
    if e - 118 > 39 {
        return None;
    }
    Some(v.trunc() as i64)
}

pub fn unfix(q: i64) -> f64 {
    q as f64 / FIX_SCALE
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn random123_known_answers() {
        assert_eq!(philox4x32_10([0; 4], [0; 2]), [0x6627E8D5, 0xE169C58D, 0xBC57AC4C, 0x9B00DBD8]);
        assert_eq!(
            philox4x32_10([0xFFFF_FFFF; 4], [0xFFFF_FFFF; 2]),
            [0x408F276D, 0x41C83B0E, 0xA20BC7C6, 0x6D5451FD]
        );
        assert_eq!(
            philox4x32_10([0x243F6A88, 0x85A308D3, 0x13198A2E, 0x03707344], [0xA4093822, 0x299F31D0]),
            [0xD16CFE09, 0x94FDCCEB, 0x5001E420, 0x24126EA1]
        );
    }

    #[test]
    fn key_scheme() {
        assert_eq!(derive_key((5u64 << 32) | 77, 3), [77, 5 ^ 3]);
    }

    #[test]
    fn fixed_point() {
        assert_eq!(fix(1.0), Some(1i64 << 32));
        assert_eq!(fix(-1.0), Some(-(1i64 << 32)));
        assert_eq!(fix(0.5), Some(1i64 << 31));
        assert_eq!(fix(-1e-12), Some(0));
        assert_eq!(fix(f32::NAN), None);
        assert_eq!(fix(3.0e9), None);
        assert_eq!(fix(-2.25), Some(-(9i64 << 30)));
    }
}
