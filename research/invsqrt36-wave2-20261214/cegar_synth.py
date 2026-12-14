#!/usr/bin/env python3
"""Native-XOR CryptoMiniSat + PySAT CEGAR multiplicative-complexity synthesizer for GitHub CI & Kaggle."""
import argparse
import json
import random
import time
from pathlib import Path


def eval_circuit(gates, outs, xb):
    vals = list(xb)
    for ac, aw, bc, bw in gates:
        A = ac
        B = bc
        for i, v in enumerate(vals):
            if aw[i]:
                A ^= v
            if bw[i]:
                B ^= v
        vals.append(A & B)
    res = []
    for oc, ow in outs:
        v = oc
        for i, x in enumerate(vals):
            if ow[i]:
                v ^= x
        res.append(v)
    return res


def format_circuit(names, out_names, gates, outs):
    vnames = list(names) + [f"G{t+1}" for t in range(len(gates))]
    def fmt(c, w):
        ts = (["1"] if c else []) + [vnames[i] for i, b in enumerate(w) if b]
        return " ^ ".join(ts) if ts else "0"
    lines = []
    for t, (ac, aw, bc, bw) in enumerate(gates):
        lines.append(f"  G{t+1} = ({fmt(ac, aw)}) & ({fmt(bc, bw)})")
    for j, (oc, ow) in enumerate(outs):
        lines.append(f"  {out_names[j]} = {fmt(oc, ow)}")
    return "\n".join(lines)


class SolverWrapper:
    """Unified wrapper supporting pycryptosat (native XOR Gauss-elim!) and pysat (cadical195/glucose42)."""
    def __init__(self, solver_name, threads=1):
        self.name = solver_name
        self.is_cms = (solver_name == "cmsat")
        if self.is_cms:
            import pycryptosat
            self.slv = pycryptosat.Solver(threads=threads)
        else:
            from pysat.solvers import Solver
            self.slv = Solver(name=solver_name)
        self.nxt = 1

    def newv(self):
        v = self.nxt
        self.nxt += 1
        return v

    def add_clause(self, cl):
        self.slv.add_clause(cl)

    def add_and(self, z, x, y):
        self.add_clause([-z, x])
        self.add_clause([-z, y])
        self.add_clause([z, -x, -y])

    def add_xor2(self, z, x, y):
        self.add_clause([-z, -x, -y])
        self.add_clause([-z, x, y])
        self.add_clause([z, -x, y])
        self.add_clause([z, x, -y])

    def add_xor_eq(self, lits, rhs_bool):
        """Enforce XOR(lits) == rhs_bool (True/False). Native Gauss-elim in CryptoMiniSat!"""
        if not lits:
            if rhs_bool:
                self.add_clause([])
            return
        if self.is_cms:
            # pycryptosat requires positive vars only in add_xor_clause; flip rhs for negative lits
            pos = []
            rhs = bool(rhs_bool)
            for l in lits:
                if l < 0:
                    pos.append(-l)
                    rhs = not rhs
                else:
                    pos.append(l)
            self.slv.add_xor_clause(pos, rhs)
        else:
            if len(lits) == 1:
                self.add_clause([lits[0] if rhs_bool else -lits[0]])
                return
            # Balanced binary XOR tree (shallow depth for CDCL!)
            cur = list(lits)
            while len(cur) > 2:
                nxt = []
                for i in range(0, len(cur), 2):
                    if i + 1 < len(cur):
                        z = self.newv()
                        self.add_xor2(z, cur[i], cur[i + 1])
                        nxt.append(z)
                    else:
                        nxt.append(cur[i])
                cur = nxt
            a, b = cur[0], cur[1]
            if not rhs_bool:
                self.add_clause([-a, b])
                self.add_clause([a, -b])
            else:
                self.add_clause([a, b])
                self.add_clause([-a, -b])

    def solve(self):
        if self.is_cms:
            sat, sol = self.slv.solve()
            if not sat:
                return None
            return sol  # 1-indexed list/tuple of bools: sol[v] is True/False
        else:
            ok = self.slv.solve()
            if not ok:
                return None
            m = set(self.slv.get_model())
            return m

    def val(self, model, v):
        if self.is_cms:
            return 1 if (v < len(model) and model[v]) else 0
        return 1 if v in model else 0

    def close(self):
        if not self.is_cms:
            self.slv.delete()


def solve_cegar(
    X_bits,
    Y_bits,
    names,
    out_names,
    k_gates,
    solver_name="cmsat",
    threads=4,
    seed=0,
    time_limit=1800,
    max_sols=2,
    init_rows=6,
    cegar_batch=2,
    extra_deg2_targets=None,
    fix_g0=None,
):
    t0 = time.time()
    rng = random.Random(seed)
    K = len(X_bits)
    n_in = len(X_bits[0])
    n_out = len(Y_bits[0])

    sw = SolverWrapper(solver_name, threads=threads)
    a_c = [sw.newv() for _ in range(k_gates)]
    b_c = [sw.newv() for _ in range(k_gates)]
    a_w = [[sw.newv() for _ in range(n_in + t)] for t in range(k_gates)]
    b_w = [[sw.newv() for _ in range(n_in + t)] for t in range(k_gates)]
    o_c = [sw.newv() for _ in range(n_out)]
    o_w = [[sw.newv() for _ in range(n_in + k_gates)] for _ in range(n_out)]

    def add_lex_lt(xs, ys):
        n = len(xs)
        eq_prev = None
        for i in range(n - 1, -1, -1):
            x, y = xs[i], ys[i]
            if eq_prev is None:
                sw.add_clause([-x, y])
                eq_cur = sw.newv()
                sw.add_clause([-eq_cur, -x, y])
                sw.add_clause([-eq_cur, x, -y])
                sw.add_clause([eq_cur, x, y])
                sw.add_clause([eq_cur, -x, -y])
                eq_prev = eq_cur
            else:
                sw.add_clause([-eq_prev, -x, y])
                if i > 0:
                    eq_cur = sw.newv()
                    sw.add_clause([-eq_cur, eq_prev])
                    sw.add_clause([-eq_cur, -x, y])
                    sw.add_clause([-eq_cur, x, -y])
                    sw.add_clause([eq_cur, -eq_prev, x, y])
                    sw.add_clause([eq_cur, -eq_prev, -x, -y])
                    eq_prev = eq_cur
                else:
                    sw.add_clause([-eq_prev, -x])
                    sw.add_clause([-eq_prev, y])

    for t in range(k_gates):
        sw.add_clause(a_w[t])
        sw.add_clause(b_w[t])
        add_lex_lt(a_w[t], b_w[t])
        uses = [o_w[j][n_in + t] for j in range(n_out)]
        for t2 in range(t + 1, k_gates):
            uses.append(a_w[t2][n_in + t])
            uses.append(b_w[t2][n_in + t])
        sw.add_clause(uses)

    if fix_g0 is not None:
        ac0, aw0, bc0, bw0 = fix_g0
        sw.add_clause([a_c[0] if ac0 else -a_c[0]])
        sw.add_clause([b_c[0] if bc0 else -b_c[0]])
        for i in range(n_in):
            sw.add_clause([a_w[0][i] if aw0[i] else -a_w[0][i]])
            sw.add_clause([b_w[0][i] if bw0[i] else -b_w[0][i]])

    def add_row(r):
        xb = X_bits[r]
        gv = [sw.newv() for _ in range(k_gates)]
        for t in range(k_gates):
            A = sw.newv()
            B = sw.newv()
            ll = [A, a_c[t]]
            rl = [B, b_c[t]]
            for i in range(n_in):
                if xb[i]:
                    ll.append(a_w[t][i])
                    rl.append(b_w[t][i])
            for s in range(t):
                la = sw.newv()
                sw.add_and(la, a_w[t][n_in + s], gv[s])
                ll.append(la)
                rb = sw.newv()
                sw.add_and(rb, b_w[t][n_in + s], gv[s])
                rl.append(rb)
            sw.add_xor_eq(ll, False)
            sw.add_xor_eq(rl, False)
            sw.add_and(gv[t], A, B)
        for j in range(n_out):
            ol = [o_c[j]]
            for i in range(n_in):
                if xb[i]:
                    ol.append(o_w[j][i])
            for s in range(k_gates):
                og = sw.newv()
                sw.add_and(og, o_w[j][n_in + s], gv[s])
                ol.append(og)
            sw.add_xor_eq(ol, bool(Y_bits[r][j]))

    idxs = list(range(K))
    rng.shuffle(idxs)
    n_seed = min(K, init_rows)
    added = set()
    for r in idxs[:n_seed]:
        added.add(r)
        add_row(r)

    print(
        f"[START] k={k_gates}, n_in={n_in}, n_out={n_out}, K={K}, solver={solver_name}(thr={threads}), seed={seed}, init_rows={len(added)}",
        flush=True,
    )

    sols = []
    it = 0
    while time.time() - t0 < time_limit:
        it += 1
        model = sw.solve()
        dt = time.time() - t0
        if model is None:
            print(f"[UNSAT] k={k_gates} proved UNSAT in {it} iters ({len(added)}/{K} rows), {dt:.2f}s!", flush=True)
            break
        gates = [
            (sw.val(model, a_c[t]), [sw.val(model, v) for v in a_w[t]],
             sw.val(model, b_c[t]), [sw.val(model, v) for v in b_w[t]])
            for t in range(k_gates)
        ]
        outs = [(sw.val(model, o_c[j]), [sw.val(model, v) for v in o_w[j]]) for j in range(n_out)]
        bad = [r for r in range(K) if eval_circuit(gates, outs, X_bits[r]) != Y_bits[r]]
        if not bad:
            p2_ok = True
            p2_miss = 0
            if extra_deg2_targets:
                full = (1 << K) - 1
                wvecs = [0] * (n_in + k_gates)
                for r in range(K):
                    vals = list(X_bits[r])
                    for ac, aw, bc, bw in gates:
                        A, B = ac, bc
                        for i, v in enumerate(vals):
                            if aw[i]: A ^= v
                            if bw[i]: B ^= v
                        vals.append(A & B)
                    for i, v in enumerate(vals):
                        if v: wvecs[i] |= 1 << r
                piv = {}
                def add_p(v):
                    while v:
                        p = v.bit_length() - 1
                        if p in piv: v ^= piv[p]
                        else: piv[p] = v; break
                add_p(full)
                for w in wvecs: add_p(w)
                for i in range(len(wvecs)):
                    for j in range(i + 1, len(wvecs)):
                        add_p(wvecs[i] & wvecs[j])
                for tv in extra_deg2_targets:
                    v = tv
                    while v:
                        p = v.bit_length() - 1
                        if p in piv: v ^= piv[p]
                        else: break
                    if v != 0:
                        p2_ok = False
                        p2_miss += 1
            print(
                f"[*** JACKPOT SAT ***] k={k_gates}, sol#{len(sols)+1}, it={it}, rows={len(added)}/{K}, p2_ok={p2_ok}(miss={p2_miss}), t={dt:.2f}s",
                flush=True,
            )
            print(format_circuit(names, out_names, gates, outs), flush=True)
            sols.append({"gates": gates, "outs": outs, "p2_ok": p2_ok, "p2_miss": p2_miss, "time": dt})
            if len(sols) >= max_sols and p2_ok:
                break
            blk = []
            for t in range(k_gates):
                for v in [a_c[t], b_c[t]] + a_w[t] + b_w[t]:
                    blk.append(-v if sw.val(model, v) else v)
            sw.add_clause(blk)
        else:
            rng.shuffle(bad)
            for r in bad[:cegar_batch]:
                if r not in added:
                    added.add(r)
                    add_row(r)
            if it % 5 == 0 or len(bad) <= 5:
                print(f"  [iter {it:3d}] rows={len(added):4d}/{K} | bad={len(bad):4d} | t={dt:.2f}s", flush=True)

    sw.close()
    return sols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True)
    ap.add_argument("--job", required=True)
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--solver", default="cmsat")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--init-rows", type=int, default=6)
    ap.add_argument("--batch", type=int, default=2)
    ap.add_argument("--time-limit", type=int, default=1800)
    ap.add_argument("--max-sols", type=int, default=2)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    pack = json.loads(Path(args.targets).read_text())
    extra_p2 = None
    fix_g0 = None

    if args.job == "isqrt_m69":
        d = pack["isqrt_m69"]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _ in d["rows"]]
        Y_bits = [y for _, y in d["rows"]]
        names, out_names = d["names"], d["out_names"]
    elif args.job == "isqrt_m69_p4":
        d = pack["isqrt_m69"]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _ in d["rows"]]
        Y_bits = [y for _, y in d["rows"]]
        names, out_names = d["names"], d["out_names"]
        # Fix G0 = (1 ^ u1 ^ u2) & (1 ^ u1 ^ u3) (note lex_lt: [0,1,1,0,0,0] < [0,1,0,1,0,0] -> MSB u3 > u2!)
        fix_g0 = (1, [0, 1, 1, 0, 0, 0], 1, [0, 1, 0, 1, 0, 0])
    elif args.job == "isqrt_s03":
        d = pack["isqrt_s03"]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _ in d["rows"]]
        Y_bits = [y for _, y in d["rows"]]
        names, out_names = d["names"], d["out_names"]
    elif args.job == "isqrt_s13":
        d = pack["isqrt_s13"]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _ in d["rows"]]
        Y_bits = [y for _, y in d["rows"]]
        names, out_names = d["names"], d["out_names"]
    elif args.job == "b1b2_fwd_all5":
        d = pack["b1b2_fwd"]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _ in d["rows"]]
        Y_bits = [y for _, y in d["rows"]]
        names, out_names = d["names"], d["out_names"]
    elif args.job == "b1b2_fwd_h2_p2q23":
        d = pack["b1b2_fwd"]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _ in d["rows"]]
        Y_bits = [y[:4] for _, y in d["rows"]]
        q23_vec = sum((y[4] << r) for r, (_, y) in enumerate(d["rows"]))
        extra_p2 = [q23_vec]
        names, out_names = d["names"], d["out_names"][:4]
    elif args.job == "b1b2_rev_h0_p2all10":
        d = pack["b1b2_rev"]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _, _ in d["rows"]]
        Y_bits = [y for _, y, _ in d["rows"]]
        extra_p2 = [sum((phi[c] << r) for r, (_, _, phi) in enumerate(d["rows"])) for c in range(10)]
        names, out_names = d["names"], d["out_names"]
    elif args.job == "b1b2_rev_h0_and_b1407":
        d = pack["b1b2_rev"]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _, _ in d["rows"]]
        Y_bits = [y + [phi[9]] for _, y, phi in d["rows"]]
        names, out_names = d["names"], d["out_names"] + ["b1407"]
    elif args.job in pack:
        d = pack[args.job]
        X_bits = [[(x >> i) & 1 for i in range(d["n_in"])] for x, _ in d["rows"]]
        Y_bits = [y for _, y in d["rows"]]
        names, out_names = d["names"], d["out_names"]
    else:
        raise ValueError(f"Unknown job: {args.job}")

    sols = solve_cegar(
        X_bits,
        Y_bits,
        names,
        out_names,
        k_gates=args.k,
        solver_name=args.solver,
        threads=args.threads,
        seed=args.seed,
        time_limit=args.time_limit,
        max_sols=args.max_sols,
        init_rows=args.init_rows,
        cegar_batch=args.batch,
        extra_deg2_targets=extra_p2,
        fix_g0=fix_g0,
    )
    Path(args.out).write_text(json.dumps({"job": args.job, "k": args.k, "solver": args.solver, "seed": args.seed, "sols": sols}, indent=2))
    print(f"[DONE] Saved {len(sols)} solutions to {args.out}", flush=True)


if __name__ == "__main__":
    main()
