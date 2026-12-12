"""Apply an angle delta to captured Z_POW columns, greedily drop small rotations
that keep the min margin >= FLOOR, then run polish.py's exact affine CCX
simplification and dead-write removal. Usage: build.py parent.kmb delta.json out.kmb [floor]"""
import importlib.util, json, sys
from fractions import Fraction
import numpy as np
import kickmix as km
spec = importlib.util.spec_from_file_location("polish", __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "polish.py"))
pol = importlib.util.module_from_spec(spec); spec.loader.exec_module(pol)
src, patch, dest = sys.argv[1:4]
P = np.load("P.npy", mmap_mode="r"); angles = json.load(open("angles.json"))
err = np.load("err.npy"); tol = np.load("tol.npy"); N = len(err)
delta = json.load(open(patch))
for k, d in delta.items():
    angles[int(k)] += int(d)
    np.add(err, int(d), where=np.unpackbits(P[int(k)], count=N, bitorder="little").view(bool), out=err)
margin = tol - np.abs(err)
floor = int(sys.argv[4]) if len(sys.argv) > 4 else int(margin.min())
assert margin.min() >= floor > 0, (margin.min(), floor)
removed = []
for i in sorted(range(len(angles)), key=lambda j: int(np.bitwise_count(P[j]).sum())):
    a = ((angles[i] + (1 << 63)) % (1 << 64)) - (1 << 63)
    if not a or a % (1 << 61) == 0 or abs(a) > 2**42:
        continue
    m = np.unpackbits(P[i], count=N, bitorder="little").view(bool)
    if np.all(np.abs(err[m] - a) <= tol[m] - floor):
        err[m] -= a; removed.append(i); angles[i] = 0
print("floor", floor, "removed", len(removed), removed, flush=True)
lines = str(km.Circuit.from_file(src)).splitlines()
out = []; i = 0
for l in lines:
    if l.startswith("Z_POW"):
        w = angles[i] % (1 << 64); i += 1
        if not w: continue
        l = l.split()[0] + " " + l.split()[1] + " " + pol.encode(w)
    out.append(l)
assert i == len(angles)
out = pol.simplify(out)
while True:
    prev = len(out); out = pol.drop(out)
    if prev == len(out): break
c = km.Circuit("\n".join(out) + "\n")
rot = sum(l.startswith("Z_POW ") and (Fraction(l.split()[-1]) * 4).denominator != 1 for l in out)
print("ops", len(c), "paid", sum(l.startswith(("CCX ", "CSWAP ")) for l in out), "rot", rot, "margin", int((tol - np.abs(err)).min()))
c.to_file(dest, format="kmb")
