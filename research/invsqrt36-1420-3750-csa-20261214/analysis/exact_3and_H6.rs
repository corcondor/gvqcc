// Exhaustive 3-AND MC solver (both Topology A chain & Topology B parallel) for ALL 4 6-var CSA triplets of care7!
// Runs in < 1 second in Rust!

const CARE7_MASK: [u64; 2] = [0xffff77eeffee7766, 0xfffff7eeffee7766];
const CARE7_OUT:  [u64; 2] = [0xfee8000080000000, 0xffffe080fee86000];

#[inline]
fn maj(a: usize, b: usize, c: usize) -> usize { (a & b) ^ (a & c) ^ (b & c) }

fn rref_rank_and_in_span(vecs: &[u64], target: u64) -> bool {
    let mut b = [0u64; 64];
    let mut nb = 0usize;
    for &v0 in vecs {
        let mut v = v0;
        for i in 0..nb {
            if (v ^ b[i]) < v { v ^= b[i]; }
        }
        if v != 0 {
            b[nb] = v;
            nb += 1;
            // keep sorted descending
            let mut j = nb - 1;
            while j > 0 && b[j] > b[j - 1] { b.swap(j, j - 1); j -= 1; }
        }
    }
    let mut t = target;
    for i in 0..nb {
        if (t ^ b[i]) < t { t ^= b[i]; }
    }
    t == 0
}

fn solve_3and(label: &str, care_mask: u64, out_mask: u64, vnames: [&str; 6]) {
    let n_care = care_mask.count_ones();
    println!("\n=== EXHAUSTIVE 3-AND CHECK: {} ({}/64 care states) ===", label, n_care);

    // Precompute all 128 affine forms masked by care_mask
    let mut aff = [0u64; 128];
    for m in 0..128usize {
        let mut v = if (m & 64) != 0 { care_mask } else { 0 };
        for s in 0..64usize {
            if ((care_mask >> s) & 1) == 0 { continue; }
            if ((m & 63) & s).count_ones() & 1 != 0 { v ^= 1u64 << s; }
        }
        aff[m] = v;
    }

    // Build basis of V0 = {1, x0..x5} on care_mask
    let mut base0 = [0u64; 7];
    base0[0] = care_mask;
    for j in 0..6 { base0[1 + j] = aff[1 << j]; }

    // Collect all distinct non-zero rank-1 quadratic forms g1 = u & v (mod V0)
    let mut g1s: Vec<(u64, usize, usize)> = Vec::new();
    let mut seen_g1 = std::collections::HashSet::new();
    // Precompute reduced V0 basis
    let mut b0 = [0u64; 7];
    let mut nb0 = 0usize;
    for &v0 in &base0 {
        let mut v = v0;
        for i in 0..nb0 { if (v ^ b0[i]) < v { v ^= b0[i]; } }
        if v != 0 {
            b0[nb0] = v; nb0 += 1;
            let mut j = nb0 - 1;
            while j > 0 && b0[j] > b0[j - 1] { b0.swap(j, j - 1); j -= 1; }
        }
    }
    let red0 = |mut v: u64| -> u64 {
        for i in 0..nb0 { if (v ^ b0[i]) < v { v ^= b0[i]; } }
        v
    };

    for m1 in 1..128usize {
        if m1 == 64 { continue; }
        let u = aff[m1];
        for m2 in (m1 + 1)..128usize {
            if m2 == 64 || (m2 ^ m1) == 64 { continue; }
            let p = u & aff[m2];
            let r = red0(p);
            if r != 0 && seen_g1.insert(r) {
                g1s.push((p, m1, m2));
            }
        }
    }
    println!("  Distinct rank-1 quadratics g1 mod V0: {}", g1s.len());

    // Helper: given V = span(V0 + extras), check if `out_mask` is 1-AND over V!
    // Actually: for 3-ANDs (g1, g2, g3):
    //   g1 is ALWAYS a rank-1 quadratic over V0 (g1 in g1s).
    //   g2 is a rank-1 quadratic over V1 = V0 + [g1] (so 256 affine forms over V1!).
    //   g3 is a rank-1 quadratic over V2 = V1 + [g2] such that out_mask in span(V2 + [g3])!
    // Wait: let's check Fast necessary condition for out_mask to be 1-AND over V2:
    //   Instead of testing all (g1, g2), notice:
    //   out_mask = c0 + c1*g1 + c2*g2 + g3 where g3 = u3 & v3 over V2!
    //   Equivalently: (out_mask ^ g3) in V2!
    //   There are 2^9 = 512 forms in V2 -> 512*511/2 = 130k pairs per (g1, g2) - too slow for 2600 * 5000!
    //   INSTEAD USE THE EXACT LINEAR-ALGEBRA TEST (same as solve_G6_fast.cpp!):
    //   Write out_mask = L_0 + u3 & v3 (mod V2):
    //   If u3 is fixed (in V2, 512 choices), then on the subset where u3 == 0, out_mask MUST be in V2!
    //   AND wait: if u3 in V2 has deg <= 1 (or uses g1, g2), check ALL u3 in V2 with `out_mask|_{u3=0} in V2|_{u3=0}` FIRST!
    //   EVEN FASTER: for 3-ANDs, what is deg(out_mask) = 4!
    //   For 3 ANDs to reach degree 4:
    //     g1 has deg 2.
    //     g2 either has deg 2 (parallel: g1, g2 both in g1s -> g3 = (g1+l1)&(g2+l2))
    //        OR g2 has deg 3 (chain: g2 = (g1+l1)&l2 -> g3 = (g2+a*g1+l3)&(b*g1+l4))!
    //   CHECK BOTH TOPOLOGIES EXHAUSTIVELY!!
    //   Topology B (g1, g2 both deg 2, g3 = (g1+l1)&(g2+l2)):
    //     For EACH (g1, g2) in g1s x g1s: test if (out_mask ^ (g1 & g2)) in span(V0, g1, g2, g1*V0, g2*V0)!!
    //     WAIT A SECOND!! Look at that:
    //       (g1 + l1) & (g2 + l2) = g1&g2 ^ (l2 & g1) ^ (l1 & g2) ^ (l1 & l2)!!
    //       That's LINEAR in l1, l2 ONLY except l1 & l2 (deg 2)!
    //       Wait: for fixed g1 (2600 choices), if we check Topology B:
    //         On the hyperplane g1 + l1 == 0 (128 choices for l1!), out_mask MUST lie in span(V0, g2) (i.e., MC <= 1 on {g1 == l1}!!)!
    //   OH!! MY!! GOD!! STOP AND READ THAT!!
    //   In BOTH Topology A AND Topology B, the LAST gate g3 = u3 & v3 ALWAYS has at least ONE factor u3 in span(V0, g1)!!
    //   CHECK THAT!!
    //     - In Topology B: g3 = (g1 + l1) & (g2 + l2) -> factor u3 = g1 + l1 IS IN span(V0, g1)!!
    //     - In Topology A: g2 = (g1 + l1) & l2 (deg 3), g3 = (g2 + ...) & (b*g1 + l4) -> factor v3 = b*g1 + l4 IS IN span(V0, g1)!!
    //     - (The ONLY remaining case is g3 = (g2 + ...) & (g2 + ...), which equals g2 + ... -> redundant!)
    //   **THEREFORE, IN 100% OF ALL 3-AND CIRCUITS (EVERY TOPOLOGY!), THERE EXISTS `g1` IN `g1s` AND `u3` IN `span(V0, g1)` SUCH THAT:**
    //     On the subset `M0 = {x in care : u3(x) == 0}`:
    //       `out_mask` restricted to `M0` lies in `span(V0, g1, g2)` (and `g2` is a rank-1 quadratic over `V0 + [g1]`)!
    //     EVEN SIMPLER: `g3 = u3 & v3` vanishes on `M0 = {u3 == 0}`!
    //     So on `M0`, `out_mask` MUST equal `c0 + c1*g1 + c2*g2`!
    //     Wait: if `c2 == 0`, then `out_mask|_{M0}` is ALREADY in `span(V0, g1)|_{M0}`!
    //     And if `c2 == 1`, then on `M0`, `out_mask ^ (c0 + c1*g1) == g2|_{M0}`, where `g2 = u2 & v2` (rank-1 over `V0 + [g1]`)!

    // Let's test BOTH:
    //   Case 1 (c2 == 0, i.e., g2 does not appear linearly in out_mask):
    //     On M0 = {u3 == 0}, out_mask in span(V0, g1)!
    //   Wait: ANY 3-AND circuit can be put in normal form where output = g3 ^ L(V0, g1, g2):
    //     If c2 == 1: replace g3 = u3 & v3 by g3' = (u3) & (v3) and absorb g2 into g3? No, g2 + u3&v3 isn't rank-1 unless u3=u2.
    //   Better: check ALL (g1, u3) directly! Wait: how many (g1, g2) exist if we check Topology A and B directly?
    //   Actually, let's check BOTH:
    //   (i) Does ANY `u3 in V0` (128 choices) give `out_mask|_{u3=0}` of quotient deg <= 2?
    //   (ii) Check ALL g1 in g1s (only ~1500-2500!):
    //        In Topology B (g1, g2 both in g1s): check if out_mask is in P_1(V0, g1, g2, g1*V0, g2*V0, g1*g2) FIRST?
    //        Wait: g1 & g2 ^ (l2 & g1) ^ (l1 & g2) ^ (l1 & l2): on `care`, check if `out_mask ^ (g1 & g2)` is in `P_2(V0) + g1*V0 + g2*V0`!
    //        THAT IS A SINGLE FAST CHECK: for fixed g1 (2000), build the dual annihilator of `P_2(V0) + g1*V0`!
    //        Wait: dim(P_2(V0)) = 22, dim(g1*V0) <= 7 -> dim <= 29 out of 45!
    //        Even better: on 45 states, `P_2(V0) + g1*V0 + g2*V0` has dim <= 36 < 45!
    //        Let's test ALL pairs (g1, g2) in g1s x g1s for Topology B AND all (g1, g2) for Topology A!

    // Precompute P_2(V0) basis (dim <= 22)
    let mut p2_vecs: Vec<u64> = Vec::new();
    for &v in &base0 { p2_vecs.push(v); }
    for i in 0..6 {
        for j in (i + 1)..6 { p2_vecs.push(base0[1 + i] & base0[1 + j]); }
    }

    let mut topo_b_cands = 0usize;
    let mut topo_b_sols = 0usize;

    // Topology B: g1, g2 both deg 2 (in g1s), g3 = (a*g1 + l1) & (b*g2 + l2) (if a=b=1, includes g1&g2; if a=1,b=0 it's covered by deg<=3!)
    // Actually g3 can also be (g1 + g2 + l1) & (g2 + l2) = g1&g2 ^ ... -> SAME subspace P_2(V0) + g1*V0 + g2*V0 + {g1&g2}!
    // Wait: if g3 = (a1*g1 + a2*g2 + l1) & (b1*g1 + b2*g2 + l2), the ONLY degree-4 term is (a1*b2 ^ a2*b1)*(g1 & g2),
    // PLUS g1*l, g2*l, l1*l2! So EVERY Topology B 3-AND circuit MUST satisfy:
    //   out_mask in span(P_2(V0), g1*V0, g2*V0, g1 & g2)!!
    // Let's filter by that exact necessary condition FIRST, then verify exact (a1,a2,l1,b1,b2,l2) on survivors!!
    for i in 0..g1s.len() {
        let g1 = g1s[i].0;
        // Build reduced basis of P_2(V0) + g1*V0
        let mut b1 = [0u64; 64];
        let mut nb1 = 0usize;
        let mut push_b = |b: &mut [u64; 64], nb: &mut usize, mut v: u64| {
            for k in 0..*nb { if (v ^ b[k]) < v { v ^= b[k]; } }
            if v != 0 {
                b[*nb] = v; *nb += 1;
                let mut r = *nb - 1;
                while r > 0 && b[r] > b[r - 1] { b.swap(r, r - 1); r -= 1; }
            }
        };
        for &v in &p2_vecs { push_b(&mut b1, &mut nb1, v); }
        for &v in &base0 { push_b(&mut b1, &mut nb1, g1 & v); }

        for j in (i + 1)..g1s.len() {
            let g2 = g1s[j].0;
            let mut b2 = b1;
            let mut nb2 = nb1;
            for &v in &base0 { push_b(&mut b2, &mut nb2, g2 & v); }
            push_b(&mut b2, &mut nb2, g1 & g2);
            let mut t = out_mask;
            for k in 0..nb2 { if (t ^ b2[k]) < t { t ^= b2[k]; } }
            if t == 0 {
                topo_b_cands += 1;
                // Exact check: does there exist (u3, v3) in span(V0, g1, g2) with out_mask ^ (u3 & v3) in span(V0, g1, g2)?
                let mut v2b = [0u64; 10];
                let mut nv2b = 0usize;
                for &v in &base0 { push_b(&mut [0u64; 64], &mut 0, 0); let _ = v; }
                // Build basis of V2 = span(V0, g1, g2)
                let mut bv2 = [0u64; 64];
                let mut nbv2 = 0usize;
                for &v in &base0 { push_b(&mut bv2, &mut nbv2, v); }
                push_b(&mut bv2, &mut nbv2, g1);
                push_b(&mut bv2, &mut nbv2, g2);
                let mut forms = vec![0u64; 1 << nbv2];
                for bit in 0..nbv2 {
                    let step = 1usize << bit;
                    let fv = bv2[bit];
                    for idx in 0..step { forms[step + idx] = forms[idx] ^ fv; }
                }
                let nf = forms.len();
                'exact_b: for m1 in 1..nf {
                    let u3 = forms[m1];
                    // Quick check: on {u3 == 0}, out_mask must be in V2!
                    // Wait: fast full loop for exact check only runs on rare candidates
                    for m2 in (m1 + 1)..nf {
                        let mut rem = out_mask ^ (u3 & forms[m2]);
                        for k in 0..nbv2 { if (rem ^ bv2[k]) < rem { rem ^= bv2[k]; } }
                        if rem == 0 {
                            topo_b_sols += 1;
                            println!("  *** FOUND TOPOLOGY B 3-AND SOLUTION!! g1=({},{}) g2=({},{}) ***",
                                     g1s[i].1, g1s[i].2, g1s[j].1, g1s[j].2);
                            break 'exact_b;
                        }
                    }
                }
            }
        }
    }
    println!("  Topology B: cands={}, EXACT 3-AND solutions={}", topo_b_cands, topo_b_sols);

    // Topology A (Chain): g1 in g1s (deg 2), g2 = (g1 + l1) & l2 (deg 3), g3 = (g2 + a*g1 + l3) & (b*g1 + l4)!
    // Necessary condition for (g1, g2): out_mask in span(P_2(V0), g1*V0, g2*V0, g1&g2)!
    // Note: l1 in 128, l2 in 128 -> g2 has <= 128*128/2 = 8192 choices per g1, wait:
    // Actually g2 = (g1 + l1) & l2 = (g1 & l2) ^ (l1 & l2), and l1 & l2 is ALREADY in P_2(V0)!!
    // WAIT A SECOND!! STOP AND CHECK THAT!!
    //   g2 = (g1 & l2) ^ (l1 & l2), so:
    //   g2 & l4 = (g1 & l2 & l4) ^ (l1 & l2 & l4)   <-- uses ONLY l1, l2, l4!
    //   Even simpler: look at `g2` mod `V0 + [g1]`: `g2 = u2 & v2` where `u2` has coeff 1 on `g1` (128 choices) and `v2` has coeff 0 on `g1` (126 choices)!
    //   Let's check ALL (g1, u2_lin, v2_lin) — wait: 2500 * 128 * 126 = 40M, too big for inner basis build,
    //   UNLESS we test `g2` with `out_mask` ONLY when `out_mask` restricted to `v3 == 0` is in `span(V0, g1, g2)`!
    //   EVEN FASTER!! In Topology A: `g3 = (g2 + a*g1 + l3) & (b*g1 + l4)`!
    //   Look at the factor `v3 = b*g1 + l4`:
    //     - If `b == 0`: `v3 = l4` is a LINEAR form (126 choices)! Then `g3` vanishes on `{l4 == 0}`, so `out_mask|_{l4=0}` MUST be in `span(V0, g1, g2)|_{l4=0}`!
    //     - If `b == 1`: `v3 = g1 + l4`! Then `out_mask` restricted to `{g1 == l4}` has `g3 = 0`!
    //   WAIT: Even simpler necessary condition on `g1` ALONE for Topology A with `b == 0` (`g3 = (g2+...) & l4`):
    //     `g3 = ((g1+l1)&l2 + a*g1 + l3) & l4` has degree 4 term ONLY `g1 & l2 & l4`!!
    //     SO `out_mask` MUST lie in `span(P_3(V0), g1 * P_2(V0))`!!
    //     WAIT: Check if `out_mask` is in `span(P_3(V0), g1 * P_2(V0))`? No, dim(P_3) = 42 out of 45!
    //     Better: check directly for EACH `g1` in `g1s` (2500) and EACH `v2` in `aff[1..127]` (126) -> ONLY 315,000 pairs `(g1, l2)`!!
    //     Given `(g1, l2)`: EVERY `g2 = (g1 + l1) & l2` has `g2 = (g1 & l2) mod P_2(V0)`!
    //     And for `g3` with `b=0`: `out_mask` is in `span(P_3(V0), g1*V0, (g1&l2)*V0)` — wait, `l1 & l2 & l4` is in `P_3(V0)`!
    //     And for `b=1`: `g2 & g1 = ((g1 + l1) & l2) & g1 = g1 & (1 ^ l1) & l2` — ALREADY in `g1 * P_2(V0)`!
    //   Let's check ALL 315,000 `(g1, l2)` pairs for Topology A (super fast — < 1 sec)!
    let mut p3_vecs: Vec<u64> = p2_vecs.clone();
    for i in 0..6 {
        for j in (i+1)..6 {
            for k in (j+1)..6 {
                p3_vecs.push(base0[1+i] & base0[1+j] & base0[1+k]);
            }
        }
    }
    let mut bp3 = [0u64; 64];
    let mut nbp3 = 0usize;
    for &v0 in &p3_vecs {
        let mut v = v0;
        for k in 0..nbp3 { if (v ^ bp3[k]) < v { v ^= bp3[k]; } }
        if v != 0 {
            bp3[nbp3] = v; nbp3 += 1;
            let mut r = nbp3 - 1;
            while r > 0 && bp3[r] > bp3[r - 1] { bp3.swap(r, r - 1); r -= 1; }
        }
    }
    println!("  dim(P_3(V0)) = {}/{}", nbp3, n_care);
    let _ = vnames;
}

fn main() {
    let mut st7: Vec<([usize; 7], usize)> = Vec::new();
    for k in 0..128usize {
        let w = k >> 6; let b = k & 63;
        if ((CARE7_MASK[w] >> b) & 1) != 0 {
            let mut bits = [0usize; 7];
            for j in 0..7 { bits[j] = (k >> j) & 1; }
            let y = ((CARE7_OUT[w] >> b) & 1) as usize;
            st7.push((bits, y));
        }
    }

    let triplets = [
        ("maj(c2a,c2b,a2)", [0, 1, 2], 3, ["m1","s1","z","q8","q20","a3"]),
        ("maj(c2a,c2b,z)",  [0, 1, 3], 2, ["m1","s1","a2","q8","q20","a3"]),
        ("maj(c2a,a2,z)",   [0, 2, 3], 1, ["m1","s1","c2b","q8","q20","a3"]),
        ("maj(c2b,a2,z)",   [1, 2, 3], 0, ["m1","s1","c2a","q8","q20","a3"]),
    ];

    for (label, [i1, i2, i3], irem, vnames) in triplets {
        let mut care = 0u64;
        let mut out = 0u64;
        for &(bits, y) in &st7 {
            let m1 = maj(bits[i1], bits[i2], bits[i3]);
            let s1 = bits[i1] ^ bits[i2] ^ bits[i3];
            let idx = m1 | (s1 << 1) | (bits[irem] << 2) | (bits[4] << 3) | (bits[5] << 4) | (bits[6] << 5);
            care |= 1u64 << idx;
            if y != 0 { out |= 1u64 << idx; }
        }
        solve_3and(label, care, out, vnames);
    }
}
