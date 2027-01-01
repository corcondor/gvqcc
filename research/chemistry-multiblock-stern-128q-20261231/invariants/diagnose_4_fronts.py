import sys, os, zipfile, io, subprocess
import numpy as np

sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\verifiers\dfthcsos')
from verify import heuristic_costs

# 1. Load A9 submission.npz and check if A9G3 npz exists in gvqcc_repo_3122 FETCH_HEAD
repo = r'C:\Users\81808\.openclaw\gvqcc\research\gvqcc_repo_3122'
out = subprocess.check_output(['git', '-C', repo, 'ls-tree', '-r', '--name-only', 'FETCH_HEAD'], text=True)
npz_files = [l for l in out.splitlines() if ('A9G3' in l or 'A9G2' in l or l.endswith('.npz') or l.endswith('.zip')) and '20261230' in l]
print("=== Matching A9G3/npz/zip in PR #710 ===")
for f in npz_files[:30]:
    print(" ", f)

# Load A9 from local zip (and check A9G3 if present locally)
zpath = r'C:\Users\81808\.openclaw\gvqcc\c3000\releases\Chemistry_3013_A9_128Q.zip'
with zipfile.ZipFile(zpath) as zf:
    sub = np.load(io.BytesIO(zf.read("submission.npz")))
    W = np.array(sub["W"], dtype=np.float64)        # (9, 127, 45)
    H2_I = np.array(sub["H2_I"], dtype=np.float64)  # (9, 45)
    edges = np.array(sub["tree_edges"], dtype=np.int64)

# Also check if A9G3 zip exists in FETCH_HEAD
a9g3_zip = [f for f in npz_files if 'A9G3' in f and f.endswith('.zip')]
if a9g3_zip:
    raw = subprocess.check_output(['git', '-C', repo, 'show', f'FETCH_HEAD:{a9g3_zip[0]}'])
    with zipfile.ZipFile(io.BytesIO(raw)) as zf:
        sub3 = np.load(io.BytesIO(zf.read("submission.npz")))
        W = np.array(sub3["W"], dtype=np.float64)
        H2_I = np.array(sub3["H2_I"], dtype=np.float64)
        print(f"Loaded A9G3 from {a9g3_zip[0]}!")

# FRONT 1: Exact O(45) Signed-Graph Negative-Rectangle Excess & Cut-Norm Bound
print("\n=== FRONT 1: O(45) Signed-Graph Frustration Excess on A9/A9G3 ===")
tot_lam2 = 0.0
tot_lo = 0.0
tot_cut = 0.0
tot_neg_tri = 0
for r in range(9):
    T = np.vstack([W[r], H2_I[r][None, :]])  # (128, 45)
    G = T @ T.T                               # (128, 128)
    A = np.abs(T) @ np.abs(T).T
    lam2 = 0.25 * float(np.sum(np.sum(np.abs(T), axis=0) ** 2))
    lo = 0.25 * float(np.sum(np.abs(G)))
    # Fast cut-norm lower bound via greedy 1-flip + top eigenvectors
    best_cut = 0.0
    evals, evecs = np.linalg.eigh(G)
    for idx in range(1, 12):
        s = np.where(evecs[:, -idx] >= 0, 1.0, -1.0)
        # 1-flip local max of s^T G s
        for _ in range(5):
            g = G @ s
            flips = s * g < 0
            if not np.any(flips):
                break
            i = int(np.argmin(s * g))
            s[i] = -s[i]
        val = 0.25 * float(s @ G @ s)
        if val > best_cut:
            best_cut = val
    # Count frustrated negative triangles in sign(G) (threshold > 1e-9)
    S = np.sign(np.where(np.abs(G) > 1e-12, G, 0.0))
    # Also compute exact 1-norm of (A - |G|)/4 = excess
    exc = lam2 - lo
    tot_lam2 += lam2
    tot_lo += lo
    tot_cut += best_cut
    print(f"  Block {r}: lam2={lam2:8.4f}  lo(G)={lo:8.4f}  excess={exc:7.4f}  cut_lb={best_cut:8.4f}  (lam2-cut={lam2-best_cut:7.4f})")
print(f"  TOTAL:   lam2={tot_lam2:8.4f}  lo(G)={tot_lo:8.4f}  EXCESS={tot_lam2-tot_lo:7.4f}  cut_lb={tot_cut:8.4f}")
# Score sensitivity: d(score)/d(Lambda) = score * E_gap / (lambda_eff^2)
le = 46.86445637617957
E_gap = 3.914898000028188
dscore_dLam = 236264344.95312673 * E_gap / (le * le)
print(f"  d(score)/d(Lambda) = {dscore_dLam:,.2f} per unit Lambda")
print(f"  Needed dLambda to beat 236M at 3013 paid = {(236264344.95 - 236000000.0)/dscore_dLam:.5f}")
print(f"  Total EXCESS in score units = {(tot_lam2 - tot_lo) * dscore_dLam:,.0f}")

# FRONT 2: Tree-Edges Commutation DAG & Heavy/Light Topological Grouping for J=6, 7, 8!
print("\n=== FRONT 2: Tree-Edges Commutation DAG & Light/Heavy Grouping ===")
heavy_banks = {0, 1, 5, 7, 11}
is_heavy = [ (i // 5) in heavy_banks for i in range(75) ]
# Dependency: edge i < j must preserve order if they share a vertex!
deps = [set() for _ in range(75)]
rdeps = [set() for _ in range(75)]
for i in range(75):
    u1, v1 = edges[i]
    for j in range(i + 1, 75):
        u2, v2 = edges[j]
        if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
            deps[j].add(i)
            rdeps[i].add(j)

# Greedy topological sort putting HEAVY edges as early as possible (front-loaded) vs LIGHT as late as possible
def topo_sort(priority_fn):
    indeg = [len(deps[i]) for i in range(75)]
    avail = [i for i in range(75) if indeg[i] == 0]
    order = []
    while avail:
        avail.sort(key=priority_fn)
        u = avail.pop(0)
        order.append(u)
        for v in rdeps[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                avail.append(v)
    return order

# Priority: heavy first (0), then earliest original index
ord_hfirst = topo_sort(lambda i: (0 if is_heavy[i] else 1, i))
h_pos = [idx for idx, e in enumerate(ord_hfirst) if is_heavy[e]]
print(f"Heavy-first topo order: 25 heavy edges occupy positions {min(h_pos)}..{max(h_pos)} (max={max(h_pos)}, #light before last heavy = {max(h_pos)+1-25})")
print("  Positions of heavy edges:", h_pos)
for J in [5, 6, 7, 8]:
    K = (75 + J - 1) // J
    bank_types = []
    for k in range(K):
        chunk = ord_hfirst[k*J : (k+1)*J]
        nh = sum(1 for e in chunk if is_heavy[e])
        nl = len(chunk) - nh
        bank_types.append(f"{nh}H+{nl}L")
    print(f"  J={J} (K={K:2d}): " + " | ".join(bank_types))

# Check which light edges block heavy edges!
heavy_anc = set()
stack = [i for i in range(75) if is_heavy[i]]
while stack:
    u = stack.pop()
    for p in deps[u]:
        if p not in heavy_anc:
            heavy_anc.add(p)
            stack.append(p)
light_blockers = sorted(i for i in heavy_anc if not is_heavy[i])
print(f"Light edges that are ancestors of heavy edges ({len(light_blockers)}):", [(i, i//5, tuple(edges[i])) for i in light_blockers])

# FRONT 3: Alternative (R, B, C, brot) with N+R*B <= 1024 (10 selection qubits!) or smaller Th*Q
print("\n=== FRONT 3: Alternative (R, B, C, brot=7, J=5..7) ===")
for R, B, C in [(9,127,45), (9,127,44), (8,118,45), (8,118,46), (9,105,45), (9,105,46), (10,94,45), (10,115,41), (10,127,38)]:
    hc = heuristic_costs(76, R, B, C, 7)
    nvec = 76 + R * B
    sel = (nvec - 1).bit_length()
    Q5 = hc['persistent_qubits'] + 35 + hc['temporary_qubits']
    be236_5 = (236e6 / (le * Q5) - hc['toffoli']) / 2.0
    print(f"  (R={R:2d},B={B:3d},C={C:2d}) nvec={nvec:4d} sel={sel:2d} Th={hc['toffoli']:4d} Q(J=5)={Q5:3d} BE236(J=5)={be236_5:7.1f}")
