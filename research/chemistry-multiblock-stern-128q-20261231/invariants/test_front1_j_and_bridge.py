import sys, os, subprocess
import numpy as np

wpath = r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch\a9_angle_words.npy'
W = np.load(wpath)  # (1219, 75)
N = W.shape[0]

def gf2_rank_ints(rows):
    basis = {}
    for r in rows:
        while r:
            b = r.bit_length() - 1
            if b in basis:
                r ^= basis[b]
            else:
                basis[b] = r
                break
    return len(basis)

# 1. Check INDIVIDUAL word j in 0..74: is bit 0 (or bit 1) linear on 76x16 (zero 4-corner diff)?
print("=== Individual word j bit0/bit1 4-corner diff rank on 76x16 ===")
Hgrid, Wgrid = 76, 16
for bank in range(15):
    raw_b0 = []
    xor_b0 = []
    raw_b1 = []
    xor_b1 = []
    for i in range(5):
        j = 5 * bank + i
        for is_xor, out0, out1 in [(False, raw_b0, raw_b1), (True, xor_b0, xor_b1)]:
            col = W[:, j] if (not is_xor or bank == 0) else (W[:, j] ^ W[:, j - 5])
            for bit, out in [(0, out0), (1, out1)]:
                v = (col >> bit) & 1
                # Count nonzero 4-corner diffs on 76x16
                g = v[:Hgrid*Wgrid].reshape(Hgrid, Wgrid)
                d = g[1:, 1:] ^ g[1:, :1] ^ g[:1, 1:] ^ g[:1, :1]
                out.append(int(d.sum()))
    print(f"  Bank {bank:2d}: raw_b0={raw_b0} | xor_b0={xor_b0} | xor_b1={xor_b1}")

# 2. Check J=10 (8 banks: pairing Bank 0+1, 2+3, 4+5, ...) and J=6 on raw vs XOR!
# Specifically: what is the 76x16 rank(K0) and rank(K1) when stacking TWO consecutive light banks (10 words = 60 bits)?
print("\n=== Stacking light banks (Banks 2+3 = 10 words, Banks 8+9 = 10 words, Banks 13+14 = 10 words) ===")
for name, b_list in [("Bank 3 alone (J=5)", [3]), ("Bank 2+3 (J=10)", [2, 3]), ("Bank 8+9 (J=10)", [8, 9]), ("Bank 13+14 (J=10)", [13, 14])]:
    cols = [5*b + i for b in b_list for i in range(5)]
    # XOR with previous bank of same width? For J=10, Bank (2,3) XORs with Bank (0,1)!
    # Check BOTH raw W[:, cols] and W[:, cols] ^ W[:, cols-5] (J=5 XOR) and W[:, cols] ^ W[:, cols-10] (J=10 XOR)
    for mode in ["raw", "xor_prev5", "xor_prev10"]:
        if mode == "raw":
            vals = W[:, cols]
        elif mode == "xor_prev5":
            vals = W[:, cols] ^ W[:, [c - 5 for c in cols]]
        else:
            if min(cols) < 10:
                continue
            vals = W[:, cols] ^ W[:, [c - 10 for c in cols]]
        nb = 6 * len(cols)
        # Check per-x bit-rank on 76x16 (using x=1..15)
        xrks = []
        for x in range(1, 16):
            vecs = []
            for ci in range(len(cols)):
                for bit in range(6):
                    v = (vals[:Hgrid*Wgrid, ci] >> bit) & 1
                    g = v.reshape(Hgrid, Wgrid)
                    d = g[1:, x] ^ g[1:, 0] ^ g[0, x] ^ g[0, 0]
                    m = 0
                    for y in range(75):
                        if d[y]:
                            m |= (1 << y)
                    vecs.append(m)
            xrks.append(gf2_rank_ints(vecs))
        print(f"  {name:20s} [{mode:10s}] total_bits={nb:2d} per-x_ranks={xrks[:5]}.. (min={min(xrks)}, max={max(xrks)})")
