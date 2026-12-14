// Exhaustive 0.1-second Rust solver for depth-2 4-AND accumulation circuits:
//   p1, p2, p3 ALL degree-2 (rank-1 quadratics over V0)
//   p4 = (p1 ^ p2 ^ L1) & (p3 ^ L2)
//   OUT = p4 ^ L_out  (OR p4 ^ (p1^p2) ^ L_out, OR p4 ^ p3 ^ L_out)
// Wait: in ALL those cases:
//   - If OUT = p4 ^ L_out:
//       On {p3 ^ L2 == 0}: OUT == L_out (degree <= 1!!)!
//       On {p3 ^ L2 == 1}: OUT ^ L_out == p1 ^ p2 ^ L1 (a quadratic of symplectic rank <= 4, i.e., sum of <= 2 rank-1 quadratics!!)!
//   - If OUT = p4 ^ (p1 ^ p2) ^ L_out:
//       = (p1 ^ p2) & (1 ^ p3 ^ L2) ^ (L1 & (p3 ^ L2)) ^ L_out
//       -> replace L2 by 1 ^ L2 and it's the EXACT SAME CONDITION (on {p3^L2' == 0}, OUT == L1 ^ L_out, degree <= 1!!)!
//   - If OUT = p4 ^ p3 ^ L_out:
//       = (p1 ^ p2 ^ L1) & (p3 ^ L2) ^ (p3 ^ L2) ^ (L2 ^ L_out)
//       = (p1 ^ p2 ^ L1 ^ 1) & (p3 ^ L2) ^ (L2 ^ L_out) -> EXACT SAME CONDITION!!
// **SO IN 100% OF ALL DEPTH-2 ACCUMULATION CIRCUITS, THERE EXISTS `p3` (651 choices) AND `L2` (128 choices) SUCH THAT:**
//   1) On {p3 ^ L2 == 0}: OUT is AFFINE (degree <= 1 in V0)!!
//   2) On {p3 ^ L2 == 1}: (OUT ^ L_out) is a sum of <= 2 rank-1 quadratics (p1 ^ p2 ^ L1)!!
//
// ALSO test the generalization: p4 = (p1 ^ L1) & (p2 ^ p3 ^ L2) -> same up to renaming!
// Test on: G6 (be74d28c, 52 states), Triplet #2 H6 (45 states), Triplet #1 H6 (53 states)!

const CARE7_MASK: [u64; 2] = [0xffff77eeffee7766, 0xfffff7eeffee7766];
const CARE7_OUT:  [u64; 2] = [0xfee8000080000000, 0xffffe080fee86000];

const G6_ONE_M: u64 = 4503599627370495;
const G6_X: [u64; 6] = [
    3049311666787660, 3546570773915030, 4255214752728600,
    4468550613338080, 4503462255523840, 4503599560261632,
];
const G6_TGT: u64 = 3096109049540608;

#[inline]
fn maj(a: usize, b: usize, c: usize) -> usize { (a & b) ^ (a & c) ^ (b & c) }

fn in_span_masked(vecs: &[u64], mask: u64, target: u64) -> bool {
    let mut b = [0u64; 64];
    let mut nb = 0usize;
    for &v0 in vecs {
        let mut v = v0 & mask;
        for i in 0..nb { if (v ^ b[i]) < v { v ^= b[i]; } }
        if v != 0 {
            b[nb] = v; nb += 1;
            let mut j = nb - 1;
            while j > 0 && b[j] > b[j - 1] { b.swap(j, j - 1); j -= 1; }
        }
    }
    let mut t = target & mask;
    for i in 0..nb { if (t ^ b[i]) < t { t ^= b[i]; } }
    t == 0
}

fn fmt_aff(m: usize, names: [&str; 6]) -> String {
    let mut parts = Vec::new();
    if (m & 64) != 0 { parts.push("1"); }
    for j in 0..6 { if (m & (1 << j)) != 0 { parts.push(names[j]); } }
    if parts.is_empty() { "0".to_string() } else { parts.join(" ^ ") }
}

fn solve_depth2(label: &str, one: u64, xs: [u64; 6], tgt: u64, names: [&str; 6]) {
    let mut aff = [0u64; 128];
    for m in 0..128usize {
        let mut v = if (m & 64) != 0 { one } else { 0 };
        for j in 0..6 { if (m & (1 << j)) != 0 { v ^= xs[j]; } }
        aff[m] = v;
    }
    let mut base0 = [0u64; 7];
    base0[0] = one;
    for j in 0..6 { base0[1 + j] = xs[j]; }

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
    let mut g1s: Vec<(u64, usize, usize)> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for m1 in 1..128usize {
        if m1 == 64 { continue; }
        for m2 in (m1 + 1)..128usize {
            if m2 == 64 || (m2 ^ m1) == 64 { continue; }
            let p = aff[m1] & aff[m2];
            let mut r = p;
            for i in 0..nb0 { if (r ^ b0[i]) < r { r ^= b0[i]; } }
            if r != 0 && seen.insert(r) { g1s.push((p, m1, m2)); }
        }
    }

    // Build P2(V0) vectors
    let mut p2_vecs: Vec<u64> = base0.to_vec();
    for i in 0..6 { for j in (i+1)..6 { p2_vecs.push(xs[i] & xs[j]); } }

    let mut w_hits = 0usize;
    let mut p2_hits = 0usize;
    let mut exact_sols = 0usize;

    for &(p3, m3a, m3b) in &g1s {
        for m_l2 in 0..128usize {
            let w = p3 ^ aff[m_l2];
            let zmask = one & !w;
            if zmask == 0 || w == 0 { continue; }
            if in_span_masked(&base0, zmask, tgt) {
                w_hits += 1;
                // Check if tgt is in P2(V0) on w (necessary for p1 ^ p2 ^ L1)!
                if in_span_masked(&p2_vecs, w, tgt) {
                    p2_hits += 1;
                    // Find ALL L_out in aff matching tgt on zmask, and check if (tgt ^ L_out) on w is p1 ^ p2 (mod V0)!
                    for m_out in 0..128usize {
                        if ((tgt ^ aff[m_out]) & zmask) != 0 { continue; }
                        let rem_w = (tgt ^ aff[m_out]) & w;
                        // Build V0 basis on w
                        let mut bw = [0u64; 7];
                        let mut nbw = 0usize;
                        for &v0 in &base0 {
                            let mut v = v0 & w;
                            for k in 0..nbw { if (v ^ bw[k]) < v { v ^= bw[k]; } }
                            if v != 0 {
                                bw[nbw] = v; nbw += 1;
                                let mut j = nbw - 1;
                                while j > 0 && bw[j] > bw[j - 1] { bw.swap(j, j - 1); j -= 1; }
                            }
                        }
                        let redw = |mut v: u64| -> u64 {
                            v &= w;
                            for k in 0..nbw { if (v ^ bw[k]) < v { v ^= bw[k]; } }
                            v
                        };
                        let r_rem = redw(rem_w);
                        // Hash table of redw(p1) -> (m1a, m1b)
                        let mut map = std::collections::HashMap::with_capacity(g1s.len());
                        for &(p1, ma, mb) in &g1s {
                            let rp1 = redw(p1);
                            if rp1 == r_rem {
                                exact_sols += 1;
                                println!("  *** 3-AND DEPTH-2 HIT on {}! ***", label);
                            }
                            if let Some(&(ma2, mb2)) = map.get(&(rp1 ^ r_rem)) {
                                exact_sols += 1;
                                if exact_sols <= 5 {
                                    println!("  *** JACKPOT!! 0.5-PAID DEPTH-2 SOLUTION ON {}!! ***", label);
                                    println!("    p1 = ({}) & ({})", fmt_aff(ma, names), fmt_aff(mb, names));
                                    println!("    p2 = ({}) & ({})", fmt_aff(ma2, names), fmt_aff(mb2, names));
                                    println!("    p3 = ({}) & ({})", fmt_aff(m3a, names), fmt_aff(m3b, names));
                                    println!("    p4 = (p1 ^ p2 ^ L1) & (p3 ^ ({}))", fmt_aff(m_l2, names));
                                    println!("    OUT = p4 ^ ({})", fmt_aff(m_out, names));
                                }
                                break;
                            }
                            map.entry(rp1).or_insert((ma, mb));
                        }
                        break;
                    }
                }
            }
        }
    }
    println!("{}: g1s={}, w_hits(affine on w=0)={}, p2_hits(deg<=2 on w=1)={}, EXACT 0.5-paid sols={}",
             label, g1s.len(), w_hits, p2_hits, exact_sols);
}

fn main() {
    solve_depth2("G6 (be74d28c, 52 states)", G6_ONE_M, G6_X, G6_TGT, ["C11","P10","q19","u8_20","v8_26","q2"]);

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
    for (label, [i1, i2, i3], irem, names) in [
        ("Triplet #2 H6 maj(c2a,c2b,z)", [0, 1, 3], 2, ["m1","s1","a2","q8","q20","a3"]),
        ("Triplet #1 H6 maj(c2a,c2b,a2)", [0, 1, 2], 3, ["m1","s1","z","q8","q20","a3"]),
        ("Triplet #3 H6 maj(c2a,a2,z)", [0, 2, 3], 1, ["m1","s1","c2b","q8","q20","a3"]),
        ("Triplet #4 H6 maj(c2b,a2,z)", [1, 2, 3], 0, ["m1","s1","c2a","q8","q20","a3"]),
    ] {
        let mut care = 0u64;
        let mut out = 0u64;
        let mut xs = [0u64; 6];
        for &(bits, y) in &st7 {
            let m1 = maj(bits[i1], bits[i2], bits[i3]);
            let s1 = bits[i1] ^ bits[i2] ^ bits[i3];
            let v6 = [m1, s1, bits[irem], bits[4], bits[5], bits[6]];
            let idx = v6[0] | (v6[1]<<1) | (v6[2]<<2) | (v6[3]<<3) | (v6[4]<<4) | (v6[5]<<5);
            care |= 1u64 << idx;
            if y != 0 { out |= 1u64 << idx; }
            for j in 0..6 { if v6[j] != 0 { xs[j] |= 1u64 << idx; } }
        }
        solve_depth2(label, care, xs, out, names);
    }
}
