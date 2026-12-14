// Extract the EXACT 3,133,452-input reachable care set of:
//  (1) 7-var F: (c2a, c2b, a2, z, q8, q20, a3) when q11=1
//  (2) 8-var F_raw: (c2a, c2b, a2, q24, q8, q20, P5, a3) when q11=1
//  (3) 8-var (q11=0/1 included): (c2a, c2b, a2, z, q8, q20, a3, q11) -> Y9
//  (4) ALSO check if P5 is even needed for z, or what exact care set exists for (c1a, c1b, ...)!
use std::fs::File;
use std::io::{BufRead, BufReader};

#[derive(Clone, Copy)]
enum Op {
    X(u8), CX(u8, u8), CCX(u8, u8, u8), CSWAP(u8, u8, u8), SWAP(u8, u8),
    HMR(u8, u16), BitInv(u16), PUSH(u16), POP, OTHER
}
struct Inst { op: Op, cond: i32 }

fn parse_kmx(path: &str, max_ln: usize) -> (Vec<Inst>, usize) {
    let f = File::open(path).unwrap();
    let mut insts = Vec::new();
    let mut max_b = 0usize;
    for (idx, line) in BufReader::new(f).lines().enumerate() {
        let ln = idx + 1;
        if ln < 24 || ln > max_ln { continue; }
        let l = line.unwrap();
        let p: Vec<&str> = l.split_whitespace().collect();
        if p.is_empty() { continue; }
        let mut cond = -1i32;
        if let Some(pos) = p.iter().position(|&s| s == "if") {
            let b: usize = p[pos + 1][1..].parse().unwrap();
            cond = b as i32;
            if b > max_b { max_b = b; }
        }
        let qs: Vec<u8> = p[1..].iter().filter(|s| s.starts_with('q')).map(|s| s[1..].parse().unwrap()).collect();
        let bs: Vec<u16> = p[1..].iter().filter(|s| s.starts_with('b')).map(|s| s[1..].parse().unwrap()).collect();
        for &b in &bs { if (b as usize) > max_b { max_b = b as usize; } }
        let op = match p[0] {
            "X" => Op::X(qs[0]),
            "CX" => Op::CX(qs[0], qs[1]),
            "CCX" => Op::CCX(qs[0], qs[1], qs[2]),
            "CSWAP" => Op::CSWAP(qs[0], qs[1], qs[2]),
            "SWAP" => Op::SWAP(qs[0], qs[1]),
            "HMR" => Op::HMR(qs[0], bs[0]),
            "BIT_INVERT" => Op::BitInv(bs[0]),
            "PUSH_CONDITION" => Op::PUSH(bs[0]),
            "POP_CONDITION" => Op::POP,
            _ => Op::OTHER,
        };
        insts.push(Inst { op, cond });
    }
    (insts, max_b + 1)
}

#[inline]
fn maj(a: u64, b: u64, c: u64) -> u64 { (a & b) ^ (a & c) ^ (b & c) }

fn main() {
    let (insts, nb) = parse_kmx(r"be74d28c.kmx", 13806);
    let idx_13432 = 13432 - 24;
    let total: u64 = 3_133_452;

    let mut care7 = [0u8; 128];     // bit 0: seen with Y9=0, bit 1: seen with Y9=1
    let mut care8 = [0u8; 256];     // (c2a, c2b, a2, q24, q8, q20, P5, a3) with q11=1
    let mut care7_all = [0u8; 128]; // regardless of q11
    let mut errs_y9 = 0u64;

    let mut x = 1u64;
    while x <= total {
        let end = (x + 63).min(total);
        let cnt = (end - x + 1) as usize;
        let mask: u64 = if cnt == 64 { !0u64 } else { (1u64 << cnt) - 1 };

        let mut st = [0u64; 36];
        for i in 0..cnt {
            let xv = x + (i as u64);
            for b in 0..22 {
                if ((xv >> b) & 1) != 0 { st[b] |= 1u64 << i; }
            }
        }
        let mut bits = vec![0u8; nb];
        let mut cstack: Vec<u8> = Vec::new();
        let mut s0 = [0u64; 36];

        for (step, ins) in insts.iter().enumerate() {
            if step == idx_13432 { s0 = st; }
            match ins.op {
                Op::PUSH(b) => { cstack.push(bits[b as usize]); continue; }
                Op::POP => { cstack.pop(); continue; }
                _ => {}
            }
            if cstack.iter().any(|&v| v == 0) { continue; }
            if ins.cond >= 0 && bits[ins.cond as usize] == 0 { continue; }
            match ins.op {
                Op::BitInv(b) => bits[b as usize] ^= 1,
                Op::X(q) => st[q as usize] ^= mask,
                Op::CX(a, b) => st[b as usize] ^= st[a as usize],
                Op::CCX(a, b, c) => st[c as usize] ^= st[a as usize] & st[b as usize],
                Op::CSWAP(c, a, b) => {
                    let d = (st[a as usize] ^ st[b as usize]) & st[c as usize];
                    st[a as usize] ^= d; st[b as usize] ^= d;
                }
                Op::SWAP(a, b) => st.swap(a as usize, b as usize),
                Op::HMR(q, b) => { st[q as usize] = 0; bits[b as usize] = 0; }
                _ => {}
            }
        }

        let a0 = s0[3] ^ mask;
        let a1 = s0[4];
        let a2 = s0[19] ^ mask;
        let a3 = s0[2];
        let q11 = s0[11];
        let q33 = s0[33]; let q12 = s0[12]; let q20 = s0[20];
        let q8 = s0[8]; let q24 = s0[24]; let q0 = s0[0];
        let p4 = (s0[6] ^ mask) & s0[5] & (s0[10] ^ mask) & (q24 ^ mask) & s0[26];
        let p5 = p4 & q8;

        let c1a = maj(a0, q33, (q12 ^ mask) ^ q8);
        let s0a = a0 ^ q33 ^ (q12 ^ mask) ^ q8;
        let c1b = maj(s0a, q0, p4 ^ p5);

        let c2a = maj(a1, q12, q20 ^ q8 ^ p5);
        let s1a = a1 ^ q12 ^ q20 ^ q8 ^ p5;
        let c2b = maj(s1a, c1a, c1b);
        let z = q24 ^ (p5 & (q20 ^ mask));

        for i in 0..cnt {
            let gb = |v: u64| -> usize { ((v >> i) & 1) as usize };
            let y9 = gb(st[9]);
            let v_c2a = gb(c2a); let v_c2b = gb(c2b); let v_a2 = gb(a2);
            let v_z = gb(z); let v_q8 = gb(q8); let v_q20 = gb(q20); let v_a3 = gb(a3);
            let v_q11 = gb(q11); let v_q24 = gb(q24); let v_p5 = gb(p5);
            let pred = v_q11 & if v_c2a + v_c2b + v_a2 + v_z + v_q8 + 2*(v_a3 + (v_q8 & v_q20)) >= 5 { 1 } else { 0 };
            if pred != y9 { errs_y9 += 1; }

            let k7 = v_c2a | (v_c2b << 1) | (v_a2 << 2) | (v_z << 3) | (v_q8 << 4) | (v_q20 << 5) | (v_a3 << 6);
            care7_all[k7] |= 1;
            if v_q11 == 1 {
                care7[k7] |= 1 << y9;
                let k8 = v_c2a | (v_c2b << 1) | (v_a2 << 2) | (v_q24 << 3) | (v_q8 << 4) | (v_q20 << 5) | (v_p5 << 6) | (v_a3 << 7);
                care8[k8] |= 1 << y9;
            }
        }
        x = end + 1;
    }

    let c7_cnt = care7.iter().filter(|&&v| v != 0).count();
    let c7_amb = care7.iter().filter(|&&v| v == 3).count();
    let c7_all_cnt = care7_all.iter().filter(|&&v| v != 0).count();
    let c8_cnt = care8.iter().filter(|&&v| v != 0).count();
    let c8_amb = care8.iter().filter(|&&v| v == 3).count();
    println!("errs_y9 (3,133,452 inputs) = {}", errs_y9);
    println!("care7 (q11=1): {} / 128 states (ambig={}), care7_all={}/128", c7_cnt, c7_amb, c7_all_cnt);
    println!("care8 (q11=1): {} / 256 states (ambig={})", c8_cnt, c8_amb);

    // Dump care7 bitmask (lo64, hi64) and output bitmask (lo64, hi64)!
    let mut m7_lo = 0u64; let mut m7_hi = 0u64;
    let mut y7_lo = 0u64; let mut y7_hi = 0u64;
    for k in 0..64 {
        if care7[k] != 0 { m7_lo |= 1u64 << k; if care7[k] == 2 { y7_lo |= 1u64 << k; } }
    }
    for k in 64..128 {
        if care7[k] != 0 { m7_hi |= 1u64 << (k - 64); if care7[k] == 2 { y7_hi |= 1u64 << (k - 64); } }
    }
    println!("CARE7_MASK = (0x{:016x}, 0x{:016x})", m7_lo, m7_hi);
    println!("CARE7_OUT  = (0x{:016x}, 0x{:016x})", y7_lo, y7_hi);

    // Also dump care8 as hex words!
    let mut m8 = [0u64; 4]; let mut y8 = [0u64; 4];
    for k in 0..256 {
        if care8[k] != 0 { m8[k/64] |= 1u64 << (k%64); if care8[k] == 2 { y8[k/64] |= 1u64 << (k%64); } }
    }
    println!("CARE8_MASK = [0x{:016x}, 0x{:016x}, 0x{:016x}, 0x{:016x}]", m8[0], m8[1], m8[2], m8[3]);
    println!("CARE8_OUT  = [0x{:016x}, 0x{:016x}, 0x{:016x}, 0x{:016x}]", y8[0], y8[1], y8[2], y8[3]);
}
