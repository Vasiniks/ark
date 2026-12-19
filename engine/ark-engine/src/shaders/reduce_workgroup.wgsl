// Ledger reduction without subgroup operations: one workgroup tree sum per quantity.
fn reduce_and_store(lid: u32, wg_index: u32, vals: array<vec2<u32>, 8>, sg_inv: u32) {
    var v = vals;
    for (var q = 0u; q < NQ; q++) {
        var t = vec2<u32>(0u, 0u);
        if (slot_used(q)) {
            t = wg_sum64(lid, v[q]);
        }
        if (lid == 0u && wg_index < P.nwg_atoms) {
            partials[wg_index * NQ + q] = t;
        }
    }
}
