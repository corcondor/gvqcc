// Exhaustive Topology A (chain) 3-AND check for ALL 4 H6 triplets!
// In Topology A: g1 = u1 & v1 (deg 2, 651 choices),
//                g2 = (g1 + l1) & l2 (deg 3),
//                g3 = (g2 + a*g1 + l3) & (b*g1 + l4),
//                out = g3 ^ c2*g2 ^ c1*g1 ^ l5.
// Note: if b == 0, v3 = l4 (126 affine forms). On {l4 == 0}, g3 == 0, so out = c2*g2 + c1*g1 + l5!
//       if b == 1, v3 = g1 + l4 (128 affine forms). On {g1 == l4}, g3 == 0, so out = c2*g2 + c1*g1 + l5!
// Even cleaner: g2 = (g1 + l1) & l2 = (g1 & l2) ^ (l1 & l2).
// So g3 = ((g1 & l2) ^ (l1 & l2) ^ a*g1 ^ l3) & (b*g1 ^ l4):
//   - On {b*g1 ^ l4 == 0}: out is in span(V0, g1, g2) -> i.e. out is 1-AND over span(V0, g1) when c2=1, or IN span(V0, g1) when c2=0!
//   - Wait: even faster! Fix g1 (651) and fix u2_rhs = l2 (63 nonzero linear forms, + complement = 126).
//     Actually we can just test ALL (g1, l4) for b=0 and b=1? Wait: let's check BOTH c2=0 and c2=1!
//     In fact, notice: out = ((g2 + a*g1 + l3) & v3) ^ c2*g2 ^ c1*g1 ^ l5
//                         = (g2 & (v3 ^ c2)) ^ ((a*g1 + l3) & v3) ^ c1*g1 ^ l5!!
//     Let w = v3 ^ c2! Notice w is STILL of the form (b*g1 ^ l4')!
//     Then g2 & w = ((g1 + l1) & l2) & w = (g1 & l2 & w) ^ (l1 & l2 & w)!
//     Notice the ONLY term of degree >= 4 (when b=0) is (g1 & l2 & l4')!
//     And when b=1: w = g1 ^ l4', so g1 & w = g1 & (1 ^ l4'), and g2 & w = g1 & l2 & (1^l4') ^ (l1 & l2 & g1) ^ (l1 & l2 & l4')!
//     In BOTH cases (b=0 AND b=1!), EVERY term of `out` lies in:
//       span( P_3(V0),  g1 * P_2(V0) )!!
//     Wait: even sharper! For FIXED g1 (651) AND FIXED v3 = b*g1 + l4 (254 choices):
//       `out` restricted to {v3 == 0} (if c2=0) is in span(V0, g1)!
//       `out` restricted to {v3 == 1} (if c2=1) -> wait: on {w == 0}, g2 & w == 0, so `out` restricted to {w == 0} MUST lie in:
//         span( V0, g1, (a*g1 + l3) & c2 ) = span(V0, g1)!!
//     WHOA!! CHECK THAT!!
//       Let w = v3 ^ c2 (so v3 = w ^ c2).
//       When w == 0:
//         - If c2 == 0: v3 == 0 => g3 == 0 and c2*g2 == 0 => out == c1*g1 ^ l5 in span(V0, g1)!!
//         - If c2 == 1: v3 == 1 => g3 == g2 ^ a*g1 ^ l3, so g3 ^ g2 == a*g1 ^ l3 => out == (a^c1)*g1 ^ (l3^l5) in span(V0, g1)!!
//     **BINGO!! IN 100% OF ALL TOPOLOGY A 3-AND CIRCUITS, THERE EXISTS `g1` IN `g1s` (651) AND `w` IN `span(V0, g1)` (256) SUCH THAT `out` RESTRICTED TO `{w == 0}` LIES IN `span(V0, g1)`!!**
//     651 * 256 = 166,656 CHECKS TOTAL — TAKES 0.02 SECONDS IN RUST!!

const CARE7_MASK: [u64; 2] = [0xffff77eeffee7766, 0xfffff7eeffee7766];
const CARE7_OUT:  [u64; 2] = [0xfee8000080000000, 0xffffe080fee86000];

#[inline]
fn maj(a: usize, b: usize, c: usize) -> usize { (a & b) ^ (a & c) ^ (b & c) }

fn in_span_masked(vecs: &[u64], mask: u64, target: u64) -> bool {
    let mut b = [0u64; 10];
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

fn check_topo_a(label: &str, care: u64, out: u64) {
    let mut aff = [0u64; 128];
    for m in 0..128usize {
        let mut v = if (m & 64) != 0 { care } else { 0 };
        for s in 0..64usize {
            if ((care >> s) & 1) == 0 { continue; }
            if ((m & 63) & s).count_ones() & 1 != 0 { v ^= 1u64 << s; }
        }
        aff[m] = v;
    }
    let mut base0 = [0u64; 7];
    base0[0] = care;
    for j in 0..6 { base0[1 + j] = aff[1 << j]; }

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

    let mut hits = 0usize;
    let mut exact_sols = 0usize;
    for &(g1, m1, m2) in &g1s {
        let mut v1 = [0u64; 8];
        v1[..7].copy_from_slice(&base0);
        v1[7] = g1;
        // Test all 256 w in span(V0, g1): w = aff[m] ^ (b * g1)
        for bflag in 0..2usize {
            for m in 0..128usize {
                let w = if bflag == 0 { aff[m] } else { aff[m] ^ g1 };
                if w == 0 || w == care { continue; }
                let mask_zero = care & !w;
                if in_span_masked(&v1, mask_zero, out) {
                    hits += 1;
                    // On {w == 1}, we need out ^ L_0 (where L_0 in span(V0, g1) matches out on {w==0})
                    // to equal g2 on {w == 1} (for some g2 = u2 & v2 over V1)!
                    // Find ANY L_0 in span(V0, g1) matching out on mask_zero, then on mask_one = w:
                    //   out ^ L_0 = (g2 ^ L_diff) on mask_one, where L_diff in span(V0, g1)!
                    // Wait: actually `out` on `w == 1` just needs to be 1-AND over V1 restricted to `w`!
                    // Check if `out` restricted to `w` is 1-AND over V1 (only 256 forms -> 256*255/2 = 32k)!
                    let mut bv1 = [0u64; 8];
                    let mut nbv1 = 0usize;
                    for &vv0 in &v1 {
                        let mut vv = vv0 & w;
                        for k in 0..nbv1 { if (vv ^ bv1[k]) < vv { vv ^= bv1[k]; } }
                        if vv != 0 {
                            bv1[nbv1] = vv; nbv1 += 1;
                            let mut j = nbv1 - 1;
                            while j > 0 && bv1[j] > bv1[j - 1] { bv1.swap(j, j - 1); j -= 1; }
                        }
                    }
                    let mut forms = vec![0u64; 1 << nbv1];
                    for bit in 0..nbv1 {
                        let step = 1usize << bit;
                        let fv = bv1[bit];
                        for idx in 0..step { forms[step + idx] = forms[idx] ^ fv; }
                    }
                    let out_w = out & w;
                    let nf = forms.len();
                    'check_g2: for a in 1..nf {
                        let fa = forms[a];
                        for bb in (a + 1)..nf {
                            let mut rem = out_w ^ (fa & forms[bb]);
                            for k in 0..nbv1 { if (rem ^ bv1[k]) < rem { rem ^= bv1[k]; } }
                            if rem == 0 {
                                exact_sols += 1;
                                println!("  *** JACKPOT!! TOPO-A 3-AND FOUND on {}!! g1=({},{}) b={} m={} ***",
                                         label, m1, m2, bflag, m);
                                break 'check_g2;
                            }
                        }
                    }
                }
            }
        }
    }
    println!("{}: Topo-A (w==0) hits = {}, EXACT 3-AND solutions = {}", label, hits, exact_sols);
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
        ("maj(c2a,c2b,a2)", [0, 1, 2], 3),
        ("maj(c2a,c2b,z)",  [0, 1, 3], 2),
        ("maj(c2a,a2,z)",   [0, 2, 3], 1),
        ("maj(c2b,a2,z)",   [1, 2, 3], 0),
    ];
    for (label, [i1, i2, i3], irem) in triplets {
        let mut care = 0u64;
        let mut out = 0u64;
        for &(bits, y) in &st7 {
            let m1 = maj(bits[i1], bits[i2], bits[i3]);
            let s1 = bits[i1] ^ bits[i2] ^ bits[i3];
            let idx = m1 | (s1 << 1) | (bits[irem] << 2) | (bits[4] << 3) | (bits[5] << 4) | (bits[6] << 5);
            care |= 1u64 << idx;
            if y != 0 { out |= 1u64 << idx; }
        }
        check_topo_a(label, care, out);
    }
}
