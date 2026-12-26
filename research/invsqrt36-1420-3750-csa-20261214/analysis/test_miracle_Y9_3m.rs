use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

// TEST THE EXACT ONE-LINE MIRACLE EQUATION ON ALL 3,133,452 INPUTS:
//   Does  Y9 == [ HI_2 + (64 - f(q33, q12, q20, q8, q24)) - q0 - a*P4 - b*P5 < 32 ]
//   have ZERO errors across ALL 3,133,452 inputs?!
//   Also inspect (P4 == 1, q8 == 0) distribution of S = HI_2 + (64 - f) - q0!

#[derive(Clone, Copy, PartialEq, Eq)]
enum OpKind { X, CX, CCX, SWAP, CSWAP, HMR, BitInv, PushCond, PopCond, Other }
struct Op { ln: usize, kind: OpKind, q0: usize, q1: usize, q2: usize, bit: i32, cond: i32 }

fn load_ops(path: &str) -> (Vec<Op>, usize) {
    let mut bit_id: HashMap<String, i32> = HashMap::new();
    let mut nb = 0i32;
    let mut gid = |s: &str| -> i32 {
        if let Some(&id) = bit_id.get(s) { return id; }
        let id = nb; nb += 1; bit_id.insert(s.to_string(), id); id
    };
    let mut ops = Vec::new();
    for (idx, line) in BufReader::new(File::open(path).unwrap()).lines().enumerate() {
        let ln = idx + 1;
        let line = line.unwrap();
        let toks: Vec<&str> = line.trim().split_whitespace().collect();
        if toks.is_empty() || toks[0].starts_with('#') || toks[0] == "REGISTER" || toks[0] == "APPEND_TO_REGISTER" { continue; }
        let nm = toks[0];
        if nm == "PUSH_CONDITION" { ops.push(Op { ln, kind: OpKind::PushCond, q0: 0, q1: 0, q2: 0, bit: gid(toks[2]), cond: -1 }); continue; }
        if nm == "POP_CONDITION" { ops.push(Op { ln, kind: OpKind::PopCond, q0: 0, q1: 0, q2: 0, bit: -1, cond: -1 }); continue; }
        let mut cond = -1;
        let n = toks.len();
        if n >= 3 && toks[n - 2] == "if" { cond = gid(toks[n - 1]); }
        let pq = |s: &str| -> usize { s[1..].parse().unwrap() };
        let op = match nm {
            "X" => Op { ln, kind: OpKind::X, q0: pq(toks[1]), q1: 0, q2: 0, bit: -1, cond },
            "CX" => Op { ln, kind: OpKind::CX, q0: pq(toks[1]), q1: pq(toks[2]), q2: 0, bit: -1, cond },
            "CCX" => Op { ln, kind: OpKind::CCX, q0: pq(toks[1]), q1: pq(toks[2]), q2: pq(toks[3]), bit: -1, cond },
            "SWAP" => Op { ln, kind: OpKind::SWAP, q0: pq(toks[1]), q1: pq(toks[2]), q2: 0, bit: -1, cond },
            "CSWAP" => Op { ln, kind: OpKind::CSWAP, q0: pq(toks[1]), q1: pq(toks[2]), q2: pq(toks[3]), bit: -1, cond },
            "HMR" => Op { ln, kind: OpKind::HMR, q0: pq(toks[1]), q1: 0, q2: 0, bit: gid(toks[2]), cond },
            "BIT_INVERT" => Op { ln, kind: OpKind::BitInv, q0: 0, q1: 0, q2: 0, bit: gid(toks[1]), cond },
            _ => Op { ln, kind: OpKind::Other, q0: 0, q1: 0, q2: 0, bit: -1, cond },
        };
        ops.push(op);
    }
    (ops, nb as usize)
}

#[inline]
fn f_val(q33: u32, q12: u32, q20: u32, q8: u32, q24: u32) -> u32 {
    29 + q33 + 4 * q24 + (1 + 2 * q8) * (q12 + 2 * q20) + 5 * q8
}

fn main() {
    let (ops, nb) = load_ops("invsqrt36_work/be74d28c.kmx");
    let mut cbits = vec![false; nb];
    let mut cstack: Vec<bool> = Vec::new();
    let mut exec_ops: Vec<(usize, OpKind, usize, usize, usize)> = Vec::new();
    for op in &ops {
        if op.ln > 13810 { break; }
        if op.kind == OpKind::PushCond { cstack.push(cbits[op.bit as usize]); continue; }
        if op.kind == OpKind::PopCond { cstack.pop(); continue; }
        let active = cstack.iter().all(|&c| c) && (op.cond < 0 || cbits[op.cond as usize]);
        if !active { continue; }
        match op.kind {
            OpKind::BitInv => cbits[op.bit as usize] ^= true,
            OpKind::HMR => { cbits[op.bit as usize] = false; exec_ops.push((op.ln, OpKind::HMR, op.q0, 0, 0)); }
            OpKind::X | OpKind::CX | OpKind::CCX | OpKind::SWAP | OpKind::CSWAP => {
                exec_ops.push((op.ln, op.kind, op.q0, op.q1, op.q2));
            }
            _ => {}
        }
    }

    let i_13432 = exec_ops.iter().position(|x| x.0 >= 13432).unwrap();
    let i_13806 = exec_ops.iter().position(|x| x.0 >= 13806).unwrap();

    let max_x: u32 = 3_133_452;
    let mut x0: u32 = 1;

    let mut err_p4_p5 = 0u64;
    let mut err_p4_only = 0u64;
    let mut err_2p4 = 0u64;
    let mut err_p4_q33 = 0u64;
    let mut p4_q8_0_s: HashMap<u32, (u64, u64)> = HashMap::new(); // S -> (y9=0 cnt, y9=1 cnt)
    let mut p4_q8_1_s: HashMap<u32, (u64, u64)> = HashMap::new();
    let mut err_list: Vec<(u32, u32, u32, u32, u32, u32, u32, u32)> = Vec::new();

    while x0 <= max_x {
        let mut q = [0u64; 36];
        let mut valid = 0u64;
        for b in 0..64 {
            let x = x0 + b as u32;
            if x <= max_x {
                valid |= 1u64 << b;
                for k in 0..22 { if ((x >> k) & 1) != 0 { q[k] |= 1u64 << b; } }
            }
        }
        let step = |q: &mut [u64; 36], lo: usize, hi: usize| {
            for i in lo..hi {
                let (_, k, a, b, c) = exec_ops[i];
                match k {
                    OpKind::X => q[a] ^= valid,
                    OpKind::CX => q[b] ^= q[a],
                    OpKind::CCX => q[c] ^= q[a] & q[b],
                    OpKind::SWAP => q.swap(a, b),
                    OpKind::CSWAP => { let d = (q[b] ^ q[c]) & q[a]; q[b] ^= d; q[c] ^= d; }
                    OpKind::HMR => q[a] = 0,
                    _ => {}
                }
            }
        };

        step(&mut q, 0, i_13432); let q0s = q;
        step(&mut q, i_13432, i_13806); let q1s = q;

        for b in 0..64 {
            if ((valid >> b) & 1) == 0 { continue; }
            let gb = |st: &[u64; 36], w: usize| -> u32 { ((st[w] >> b) & 1) as u32 };
            let y9 = gb(&q1s, 9);
            let q26 = gb(&q0s, 26);
            let q24 = gb(&q0s, 24);
            let lo_6  = gb(&q0s, 6);
            let lo_5  = gb(&q0s, 5) ^ 1;
            let lo_10 = gb(&q0s, 10);
            let low000 = (1 ^ lo_6) & (1 ^ lo_5) & (1 ^ lo_10);
            let p4 = low000 & (1 ^ q24) & q26;
            let q33 = gb(&q0s, 33);
            let q12 = gb(&q0s, 12);
            let q20 = gb(&q0s, 20);
            let q8  = gb(&q0s, 8);
            let p5 = p4 & q8;
            let q0  = gb(&q0s, 0);
            let hi2 = ((gb(&q0s, 3) ^ 1) | (gb(&q0s, 4) << 1) | ((gb(&q0s, 19) ^ 1) << 2) | (gb(&q0s, 2) << 3) | ((gb(&q0s, 11) ^ 1) << 4)) ^ 15;
            let s = hi2 + (64 - f_val(q33, q12, q20, q8, q24)) - q0;

            if p4 == 1 && hi2 < 16 {
                let e = if q8 == 0 { p4_q8_0_s.entry(s).or_insert((0, 0)) } else { p4_q8_1_s.entry(s).or_insert((0, 0)) };
                if y9 == 0 { e.0 += 1; } else { e.1 += 1; }
            }

            let pr1 = if s < 32 + p4 + p5 { 1u32 } else { 0u32 };
            let pr2 = if s < 32 + p4 { 1u32 } else { 0u32 };
            let pr3 = if s < 32 + 2 * p4 { 1u32 } else { 0u32 };
            let pr4 = if s < 32 + p4 + p5 + (p4 & q33) { 1u32 } else { 0u32 };
            if pr1 != y9 {
                err_p4_p5 += 1;
                if err_list.len() < 20 { err_list.push((x0 + b as u32, hi2, q0, q33, q12, q20, q8, s)); }
            }
            if pr2 != y9 { err_p4_only += 1; }
            if pr3 != y9 { err_2p4 += 1; }
            if pr4 != y9 { err_p4_q33 += 1; }
        }
        x0 += 64;
    }

    println!("=== FULL 3,133,452-INPUT MIRACLE FORMULA TEST ===");
    println!("  [S < 32 + P4 + P5]             errors = {} / 3,133,452!!", err_p4_p5);
    println!("  [S < 32 + P4]                  errors = {} / 3,133,452", err_p4_only);
    println!("  [S < 32 + 2*P4]                errors = {} / 3,133,452", err_2p4);
    println!("  [S < 32 + P4 + P5 + P4*q33]    errors = {} / 3,133,452", err_p4_q33);

    println!("\n  Distribution of S on (P4==1, q8==0, HI2<16):");
    let mut ks: Vec<u32> = p4_q8_0_s.keys().copied().collect(); ks.sort();
    for s in ks {
        let (z, o) = p4_q8_0_s[&s];
        if s >= 29 && s <= 37 { println!("    S={:2}: Y9=0 -> {:5}, Y9=1 -> {:5}", s, z, o); }
    }
    println!("\n  Distribution of S on (P4==1, q8==1, HI2<16):");
    let mut ks: Vec<u32> = p4_q8_1_s.keys().copied().collect(); ks.sort();
    for s in ks {
        let (z, o) = p4_q8_1_s[&s];
        if s >= 29 && s <= 37 { println!("    S={:2}: Y9=0 -> {:5}, Y9=1 -> {:5}", s, z, o); }
    }
    if !err_list.is_empty() {
        println!("\n  First errors of [S < 32 + P4 + P5]:");
        for e in &err_list { println!("    x={}, HI2={}, q0={}, (q33,q12,q20,q8)=({},{},{},{}), S={}", e.0, e.1, e.2, e.3, e.4, e.5, e.6, e.7); }
    }
}
