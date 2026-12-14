"""Generic 36Q replay (HMR coins = 0): per non-dyadic Z_POW, its firing mask over all x,
plus the error of the full phase vs the target and the tolerance, in 2^-64 turn ticks.
Usage: cap36g.py circuit.kmb   -> cap.npz (A uint8 [N,R], ang int64 ticks, L lines, err, tol)"""
import math, sys
from fractions import Fraction
import numpy as np, kickmix as km
N = 3133452
def pack(v): return int.from_bytes(np.packbits(v, bitorder="little"), "little")
def unpack(p): return np.unpackbits(np.frombuffer(p.to_bytes((N+7)//8, "little"), np.uint8), bitorder="little", count=N)
rows = str(km.Circuit.from_file(sys.argv[1])).splitlines()
ones = (1 << N) - 1
x = np.arange(1, N+1, dtype=np.uint32)
q = [pack((x >> j) & 1) for j in range(22)] + [0]*14
sign = 0; rot = []; stack = [True]; bits = set()
for n, line in enumerate(rows, 1):
    op, *args = line.split()
    enable = stack[-1] and ("if" not in args or args[-1] in bits)
    if op == "PUSH_CONDITION": stack.append(enable); continue
    if op == "POP_CONDITION": stack.pop(); continue
    if not enable or op in ("REGISTER", "APPEND_TO_REGISTER"): continue
    if op == "BIT_INVERT": bits.symmetric_difference_update([args[0]]); continue
    if op == "HMR": bits.discard(args[1])
    idx = [int(a[1:]) for a in args if a.startswith("q")]
    if op == "Z_POW":
        wt = Fraction(args[1]) / 2; wt = (wt + Fraction(1, 2)) % 1 - Fraction(1, 2)
        rot.append((n, wt, q[idx[0]]))
    elif op == "NEG": sign ^= ones
    elif op == "X": q[idx[0]] ^= ones
    elif op == "CX": q[idx[1]] ^= q[idx[0]]
    elif op == "CCX": q[idx[2]] ^= q[idx[0]] & q[idx[1]]
    elif op in ("SWAP", "CSWAP"):
        a, b = idx[-2:]; m = (q[a] ^ q[b]) & (ones if op == "SWAP" else q[idx[0]]); q[a] ^= m; q[b] ^= m
    elif op == "HMR": q[idx[0]] = 0
    elif op in ("Z", "CZ", "CCZ"):
        m = ones
        for i in idx: m &= q[i]
        sign ^= m
    else: raise ValueError(line)
assert stack == [True] and q == [pack((x >> j) & 1) for j in range(22)] + [0]*14
roots = [math.isqrt((1 << 130) // v) for v in range(1, N+1)]
goal = np.fromiter((((z + 1) // 2) % (1 << 64) for z in roots), np.uint64, count=N)
tol = np.fromiter((z >> 25 for z in roots), np.int64, count=N)
total = unpack(sign).astype(np.uint64) << np.uint64(63)
A = []; ang = []; L = []; allm = []
for n, wt, p in rot:
    w = round(wt * (1 << 64)); u = unpack(p)
    total += u.astype(np.uint64) * np.uint64(w % (1 << 64))
    if (wt * 8).denominator != 1: A.append(u); ang.append(w); L.append(n)
    else: allm.append((n, float(wt), np.packbits(u, bitorder="little")))
err = (total - goal).view(np.int64)
print("rot", len(L), "max|err|/tol", float((np.abs(err) / tol).max()), "min margin", int((tol - np.abs(err)).min()))
import pickle; pickle.dump(allm, open("dyadic.pkl","wb"))
np.savez("cap.npz", A=np.stack(A, 1), ang=np.array(ang, np.int64), L=np.array(L), err=err, tol=tol)
