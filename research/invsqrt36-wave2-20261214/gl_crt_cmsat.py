#!/usr/bin/env python3
"""
Native-XOR CryptoMiniSat5 solver for minimal controlled-transvection (CCX conjugated by CX)
implementations of cyclic polynomial-ring shifts M^s in GL(n, GF(2)).
Uses pycryptosat add_xor_clause so CryptoMiniSat5 runs native Gaussian elimination!
"""
import argparse, json, sys, time

def mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][k] & B[k][j] for k in range(n)) & 1 for j in range(n)] for i in range(n)]

def companion(coeffs):
    n = len(coeffs)
    M = [[0]*n for _ in range(n)]
    for i in range(n - 1):
        M[i+1][i] = 1
    for i in range(n):
        M[i][n-1] = coeffs[i]
    return M

def mat_order(M):
    n = len(M)
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    cur = M
    for k in range(1, 200):
        if cur == I:
            return k
        cur = mat_mul(cur, M)
    raise RuntimeError("Order > 200")

def get_matrix(name):
    if name == "gl4_mod5":
        # x^4 + x^3 + x^2 + x + 1 (deg 4, ord 5)
        return companion([1, 1, 1, 1]), True
    elif name == "gl5_mod5_cat":
        # x^5 + 1 = (x+1)(x^4+x^3+x^2+x+1) (deg 5, ord 5, with 1 catalytic parity wire)
        M = [[0]*5 for _ in range(5)]
        for i in range(5):
            M[(i + 1) % 5][i] = 1
        return M, False
    elif name == "gl4_x2x1sq":
        # (x^2 + x + 1)^2 = x^4 + x^2 + 1 (deg 4, ord 6)
        return companion([1, 0, 1, 0]), True
    elif name == "gl5_xp1_5":
        # (x + 1)^5 = x^5 + x^4 + x + 1 (deg 5, ord 8)
        return companion([1, 1, 0, 0, 1]), True
    elif name == "gl3_x3x1":
        # x^3 + x + 1 (deg 3, ord 7)
        return companion([1, 1, 0]), True
    elif name == "gl6_xp1_6":
        # (x + 1)^6 = x^6 + x^4 + x^2 + 1 (deg 6, ord 8)
        return companion([1, 0, 1, 0, 1, 0]), True
    else:
        raise ValueError(f"Unknown matrix {name}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--fix-id", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    from pycryptosat import Solver as CmsSolver
    M, single_block = get_matrix(args.target)
    n = len(M)
    order = mat_order(M)
    k_gates = args.k
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    Ms = [I]
    for _ in range(order - 1):
        Ms.append(mat_mul(Ms[-1], M))

    print(f"[CRT-CMS] target={args.target} n={n} order={order} k={k_gates} fix_id={args.fix_id} threads={args.threads}", flush=True)
    t0 = time.time()
    slv = CmsSolver(threads=args.threads)
    nxt = [1]
    def newv():
        v = nxt[0]; nxt[0] += 1; return v
    def add_and(z, x, y):
        slv.add_clause([-z, x]); slv.add_clause([-z, y]); slv.add_clause([z, -x, -y])
    def add_xor(lits, rhs):
        slv.add_xor_clause(lits, bool(rhs))

    u = [[newv() for _ in range(n)] for _ in range(k_gates)]
    v = [[newv() for _ in range(n)] for _ in range(k_gates)]
    for t in range(k_gates):
        slv.add_clause(u[t])
        slv.add_clause(v[t])
        ps = []
        for i in range(n):
            p = newv(); add_and(p, u[t][i], v[t][i]); ps.append(p)
        add_xor(ps, 0)

    # Lossless symmetry breaking for single cyclic Jordan block: conjugate all gates by GL(n,2) -> u[0]=e0, v[0]=e1
    if single_block:
        for i in range(n):
            slv.add_clause([u[0][i] if i == 0 else -u[0][i]])
            slv.add_clause([v[0][i] if i == 1 else -v[0][i]])

    c = [[newv() for _ in range(k_gates)] for _ in range(order)]
    if args.fix_id:
        for t in range(k_gates):
            slv.add_clause([-c[0][t]])
    else:
        # Gate 0 must actually depend on s (otherwise it's a constant CX, absorbed into A), and we can assume c[0][0]=0 without loss?
        # Wait: flipping c[s][0] for all s multiplies S[s] on the RIGHT by T_0, which changes S[0] -> S[0]*T_0 and M -> T_0^-1 M T_0 (conjugate!).
        # Yes! For single_block, T_0^-1 M T_0 is conjugate to M, so fixing c[0][0]=0 AND at least one s>0 has c[s][0]=1 is 100% lossless!
        if single_block:
            slv.add_clause([-c[0][0]])
            slv.add_clause([c[s][0] for s in range(1, order)])
        # Every gate t must be non-constant across s (otherwise it's just a 0-paid CX!)
        for t in range(k_gates):
            # Not all equal to c[0][t]: at least one s has c[s][t] != c[0][t]
            diffs = []
            for s in range(1, order):
                d = newv(); add_xor([c[0][t], c[s][t], d], 0); diffs.append(d)
            slv.add_clause(diffs)

    S_final = []
    for s in range(order):
        S_cur = [[newv() for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                slv.add_clause([S_cur[i][j] if i == j else -S_cur[i][j]])
        for t in range(k_gates):
            cu = [newv() for _ in range(n)]
            for i in range(n):
                add_and(cu[i], c[s][t], u[t][i])
            dot = [newv() for _ in range(n)]
            for j in range(n):
                ps = []
                for r in range(n):
                    p = newv(); add_and(p, v[t][r], S_cur[r][j]); ps.append(p)
                add_xor(ps + [dot[j]], 0)
            S_nxt = [[newv() for _ in range(n)] for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    delta = newv(); add_and(delta, cu[i], dot[j])
                    add_xor([S_nxt[i][j], S_cur[i][j], delta], 0)
            S_cur = S_nxt
        S_final.append(S_cur)

    for s in range(1, order):
        Ms_s = Ms[s]
        for i in range(n):
            for j in range(n):
                lits = [S_final[0][i][kk] for kk in range(n) if Ms_s[kk][j]] + [S_final[s][i][j]]
                add_xor(lits, 0)

    print(f"[CRT-CMS] Built {nxt[0]-1} vars in {time.time()-t0:.2f}s. Solving...", flush=True)
    sat, sol = slv.solve()
    dt = time.time() - t0
    res = {"target": args.target, "n": n, "order": order, "k": k_gates, "fix_id": args.fix_id,
           "status": "SAT" if sat else "UNSAT", "elapsed_s": dt}
    if sat:
        val = lambda x: 1 if sol[x] else 0
        gates = []
        for t in range(k_gates):
            uv = [val(x) for x in u[t]]
            vv = [val(x) for x in v[t]]
            cs = [val(c[s][t]) for s in range(order)]
            gates.append({"u": uv, "v": vv, "ctrls": cs})
        res["gates"] = gates
        # Independent verification!
        def eval_s(s):
            S = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
            for g in gates:
                if g["ctrls"][s]:
                    uv, vv = g["u"], g["v"]
                    assert sum(uv[i] & vv[i] for i in range(n)) % 2 == 0
                    S = [[S[i][j] ^ (uv[i] & (sum(vv[r] & S[r][j] for r in range(n)) & 1)) for j in range(n)] for i in range(n)]
            return S
        S0 = eval_s(0)
        for s in range(1, order):
            assert eval_s(s) == mat_mul(S0, Ms[s]), f"Verification failed at s={s}!"
        res["verified"] = True
        print(f"*** JACKPOT SAT!! {args.target} k={k_gates} VERIFIED in {dt:.2f}s ***", flush=True)
        for t, g in enumerate(gates):
            print(f"  G{t}: u={g['u']} v={g['v']} ctrls={g['ctrls']}", flush=True)
    else:
        print(f"[CRT-CMS] UNSAT {args.target} k={k_gates} in {dt:.2f}s", flush=True)

    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)

if __name__ == "__main__":
    main()
