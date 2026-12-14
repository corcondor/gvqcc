"""Max-min-margin LP over all captured rotation angles (cutting plane). Usage: lp36.py cap.npz [cols]"""
import sys, numpy as np
from scipy.optimize import linprog
D = np.load(sys.argv[1]); A = D["A"]; err = D["err"].astype(float); tol = D["tol"].astype(float)
R = A.shape[1]; cols = list(range(R)) if len(sys.argv) < 3 else [int(c) for c in sys.argv[2].split(",")]
B = A[:, cols].astype(float); k = len(cols)
m0 = tol - np.abs(err); rows = np.argpartition(m0, 2000)[:2000]
S = 1e7
for it in range(60):
    Ar = B[rows]; e = err[rows]; t = tol[rows]
    # vars: d (k), m ; maximize m ; e + Ar d <= t - m ; -(e + Ar d) <= t - m
    c = np.r_[np.zeros(k), -1.0]
    Aub = np.r_[np.c_[Ar, np.ones(len(rows))], np.c_[-Ar, np.ones(len(rows))]] 
    bub = np.r_[t - e, t + e]
    r = linprog(c, A_ub=Aub / S, b_ub=bub / S, bounds=[(-2**40, 2**40)] * k + [(None, None)], method="highs")
    d = r.x[:k]; m = r.x[k]
    full = tol - np.abs(err + B @ d)
    bad = np.flatnonzero(full < m - 1)
    print(it, "lp m", int(m), "true min", int(full.min()), "viol", len(bad), flush=True)
    if len(bad) == 0: break
    new = bad[np.argsort(full[bad])[:3000]]
    rows = np.unique(np.r_[rows, new])
di = np.round(d).astype(np.int64)
full = tol - np.abs(err + B @ di.astype(float))
print("rounded min margin", int(full.min()), "gain", full.min() / m0.min())
np.save("delta.npy", np.c_[np.array(cols), di])
