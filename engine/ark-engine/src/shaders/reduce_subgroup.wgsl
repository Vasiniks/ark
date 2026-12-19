// Ledger reduction with subgroup operations (Features::SUBGROUP). Each int64 is split into
// four 16-bit limbs; subgroupAdd sums each limb exactly in a u32 (≤ 128 lanes × 0xffff < 2^32),
// and the limbs are recombined with carries. Subgroup leaders then append their sums to a
// workgroup list (slot order is arbitrary, but integer addition makes the result exact and
// order-independent), and NQ threads finish the sum.
var<workgroup> sg_red: array<vec2<u32>, 512>;   // NQ × up to 64 subgroups
var<workgroup> sg_count: atomic<u32>;

fn sg_sum64(v: vec2<u32>) -> vec2<u32> {
    let l0 = subgroupAdd(v.x & 0xffffu);
    let l1 = subgroupAdd(v.x >> 16u);
    let l2 = subgroupAdd(v.y & 0xffffu);
    let l3 = subgroupAdd(v.y >> 16u);
    var s = vec2<u32>(l0, 0u);
    s = add64(s, vec2<u32>(l1 << 16u, l1 >> 16u));
    s = add64(s, vec2<u32>(0u, l2));
    s = add64(s, vec2<u32>(0u, l3 << 16u));
    return s;
}

fn reduce_and_store(lid: u32, wg_index: u32, vals: array<vec2<u32>, 8>, sg_inv: u32) {
    if (lid == 0u) {
        atomicStore(&sg_count, 0u);
    }
    workgroupBarrier();
    var t: array<vec2<u32>, 8>;
    for (var q = 0u; q < Q_BAD; q++) {
        if (slot_used(q)) {
            t[q] = sg_sum64(vals[q]);
        } else {
            t[q] = vec2<u32>(0u, 0u);
        }
    }
    t[Q_BAD] = vec2<u32>(subgroupAdd(vals[Q_BAD].x), 0u);   // a small count
    if (sg_inv == 0u) {
        let slot = atomicAdd(&sg_count, 1u);
        for (var q = 0u; q < NQ; q++) {
            sg_red[slot * NQ + q] = t[q];
        }
    }
    workgroupBarrier();
    if (lid < NQ && wg_index < P.nwg_atoms) {
        let n = atomicLoad(&sg_count);
        var s = vec2<u32>(0u, 0u);
        for (var k = 0u; k < n; k++) {
            s = add64(s, sg_red[k * NQ + lid]);
        }
        partials[wg_index * NQ + lid] = s;
    }
}
