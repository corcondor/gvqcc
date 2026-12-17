# invsim.py -- exact, fast (bit-sliced over ALL 3,133,452 inputs) replay of an InvSqrt kickmix circuit for ONE global
# measurement-outcome vector, plus an exact outcome-independence checker.
#
# Why this is legitimate: in kickmix the classical bits are driven only by HMR/R outcomes (independent fair coins,
# independent of the quantum state and of x) and BIT_STORE/BIT_INVERT; every `if b` / PUSH_CONDITION uses them.  So for a
# given outcome vector the whole classical trajectory is the SAME for every x, and all x can be replayed together as
# bit-planes (lane i = input x=i+1).  A "shot" of the official verifier = one x + one outcome vector, so replaying all x
# with a global outcome vector is exactly 3,133,452 official shots (all with the same outcomes).
# Phase: exact like the official simulator -- 128-bit fixed point Z_POW angles summed per lane then rounded ONCE to
# units of 2^-64 turn (c_replay.phase_units logic); half-turn flips (Z/CZ/CCZ/NEG/HMR kicks) are tracked as a sign plane.
#
#   import sys; sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
#   import invsim as S
#   C = S.load('cand.kmb')                       # parse once
#   r0 = S.replay(C)                             # all outcomes 0
#   th0 = S.theta(r0); err = S.error(th0)        # uint64 theta, int64 error vs the official target (units 2^-64 turn)
#   r1 = S.replay(C, outcomes=S.rand_outcomes(C, seed=1))
#   S.same_theta(r0, r1)                         # True iff the final phase is identical for every x
# Everything heavy must be wrapped by the caller in heavy() (see heavy.py): one replay ~1.5-3 s, ~300 MB.
import os, sys, math, time, io
import numpy as np
from fractions import Fraction

NX = 3133452
W = (NX + 63) // 64
ALL = np.uint64(0xFFFFFFFFFFFFFFFF)
M64 = (1 << 64) - 1
CACHE = 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand/cache'

_TG = {}
# which operand positions an executed op may modify (for hooks / line scans)
_MODS = {'X': (0,), 'CX': (1,), 'CCX': (2,), 'CSWAP': (1, 2), 'SWAP': (0, 1), 'HMR': (0,), 'R': (0,)}


def targets():
    """official target / tolerance tables (uint64, units 2^-64 turn), x = 1..NX; cached by inv_par.py"""
    if not _TG:
        pt, pl = CACHE + '/target_%d.npy' % NX, CACHE + '/tol_%d.npy' % NX
        if not (os.path.exists(pt) and os.path.exists(pl)):
            sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/verifiers/invsqrt')
            import verify_submission_invsqrt as V
            spec = V.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=64)
            os.makedirs(CACHE, exist_ok=True)
            tg, tl = V.reference_values(spec, np.arange(1, NX + 1, dtype=np.uint64))
            np.save(pt, tg); np.save(pl, tl)
        _TG['t'] = np.load(pt); _TG['l'] = np.load(pl)
    return _TG['t'], _TG['l']


class Circ:
    pass


def load(path):
    """parse a .kmb/.kmx into an op list.  op = (lineno, name, qargs, bargs, cond, n_angle)
    n_angle = exact half-turn angle * 2^127 as a Python int (Z_POW only).  lineno = index in str(circuit) (1-based)."""
    import kickmix as km
    fmt = 'kmx' if str(path).endswith('.kmx') else 'kmb'
    c = km.Circuit.from_file(str(path), format=fmt)
    lines = str(c).split('\n')
    ops, xreg = [], []
    nq = c.num_qubits
    for i, l in enumerate(lines):
        if not l:
            continue
        if l.startswith('APPEND_TO_REGISTER'):
            xreg.append(int(l.split()[1][1:])); continue
        if l.startswith('REGISTER'):
            continue
        cond = -1
        if ' if b' in l:
            l, cs = l.split(' if b'); cond = int(cs)
        t = l.split(' ')
        name = t[0]
        q, b, n = [], [], None
        if name == 'PUSH_CONDITION':
            pass
        elif name == 'Z_POW':
            q = [int(t[1][1:])]
            fr = Fraction(t[2]) * (1 << 127)
            assert fr.denominator == 1, 'angle not a 127-bit dyadic: %s' % t[2][:30]
            n = int(fr)
        else:
            for a in t[1:]:
                if a[0] == 'q':
                    q.append(int(a[1:]))
                elif a[0] == 'b':
                    b.append(int(a[1:]))
        ops.append((i + 1, name, tuple(q), tuple(b), cond, n))
    C = Circ()
    C.path, C.ops, C.xreg, C.nq, C.nb = str(path), ops, xreg, nq, c.num_bits
    C.lines = lines
    C.circuit = c
    C.hmr = [k for k, o in enumerate(ops) if o[1] in ('HMR', 'R')]      # indices (into ops) of random-outcome ops
    return C


def x_planes(nq, xreg):
    xs = np.arange(1, NX + 1, dtype=np.uint64)
    Q = np.zeros((nq, W), dtype=np.uint64)
    for i, q in enumerate(xreg):
        bits = ((xs >> np.uint64(i)) & np.uint64(1)).astype(np.uint8)
        pk = np.packbits(bits, bitorder='little')
        pad = np.zeros(W * 8, dtype=np.uint8); pad[:len(pk)] = pk
        Q[q] = pad.view(np.uint64)
    return Q


def unpack(plane):
    return np.unpackbits(plane.view(np.uint8), bitorder='little')[:NX]


def rand_outcomes(C, seed=0, p=0.5):
    """one random outcome bit per HMR/R op (in op order)"""
    rng = np.random.default_rng(seed)
    return (rng.random(len(C.hmr)) < p).astype(np.uint8)


def replay(C, outcomes=None, snap_ops=(), want_exec=False, hook=None):
    """outcomes: None (all 0) or array aligned with C.hmr.  Returns dict(Q_end, sign, sign_const, zpow, nexec, texec, snaps).
    zpow = list of (op_index, qubit, n_angle, plane copy) for the Z_POW that were EXECUTED."""
    Q = x_planes(C.nq, C.xreg)
    B = np.zeros(C.nb + 8, dtype=bool)
    sign = np.zeros(W, dtype=np.uint64)
    sign_const = 0
    cur = True
    stack = []
    zpow = []
    hm = {k: i for i, k in enumerate(C.hmr)}
    snaps = {}
    snapset = set(snap_ops)
    nexec = 0
    texec = 0
    ex_per_op = np.zeros(len(C.ops), dtype=np.uint8) if want_exec else None
    for k, (ln, name, a, bb, cond, n) in enumerate(C.ops):
        if k in snapset:
            snaps[k] = Q.copy()
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        if not (cur and (cond < 0 or B[cond])):
            continue
        if want_exec:
            ex_per_op[k] = 1
        nexec += 1
        if hook is not None and name in _MODS:
            hook_pending = (k, [a[i] for i in _MODS[name]])
        else:
            hook_pending = None
        if name == 'X':
            Q[a[0]] ^= ALL
        elif name == 'CX':
            Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX':
            Q[a[2]] ^= Q[a[0]] & Q[a[1]]; texec += 1
        elif name == 'CCZ':
            sign ^= Q[a[0]] & Q[a[1]] & Q[a[2]]; texec += 1
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]
            Q[a[1]] ^= d; Q[a[2]] ^= d; texec += 1
        elif name == 'SWAP':
            tmp = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = tmp
        elif name == 'Z':
            sign ^= Q[a[0]]
        elif name == 'CZ':
            sign ^= Q[a[0]] & Q[a[1]]
        elif name == 'NEG':
            sign_const ^= 1
        elif name == 'HMR' or name == 'R':
            r = 0 if outcomes is None else int(outcomes[hm[k]])
            if r:
                sign ^= Q[a[0]]
            Q[a[0]] = 0
            if name == 'HMR':
                B[bb[0]] = bool(r)
        elif name == 'BIT_INVERT':
            B[bb[0]] = not B[bb[0]]
        elif name == 'BIT_STORE0':
            B[bb[0]] = False
        elif name == 'BIT_STORE1':
            B[bb[0]] = True
        elif name == 'Z_POW':
            zpow.append((k, a[0], n, Q[a[0]].copy()))
        else:
            raise RuntimeError('unknown op ' + name)
        if hook_pending is not None:
            hook(hook_pending[0], hook_pending[1], Q)
    assert not stack
    return dict(Q_end=Q, sign=sign, sign_const=sign_const, zpow=zpow, nexec=nexec, texec=texec, snaps=snaps, ex=ex_per_op)


def phase_units(terms, sign_plane=None, sign_const=0):
    """exact sum of fixed-point (n/2^127 half-turn) angles over bit planes, rounded ONCE like the official
    half_turns_to_units; uint64 array (units of 2^-64 turn, mod 1 turn).  terms: list of (n:int, plane)."""
    A0 = np.zeros(NX, dtype=np.uint64)
    A1 = np.zeros(NX, dtype=np.uint64)
    AH = np.zeros(NX, dtype=np.int64)
    for n, plane in terms:
        b = unpack(plane).astype(np.uint64)
        nn = n % (1 << 128)
        hi = nn >> 64
        lo = nn & M64
        hs = hi - (1 << 64) if hi >= (1 << 63) else hi
        A0 += b * np.uint64(lo & 0xFFFFFFFF)
        A1 += b * np.uint64(lo >> 32)
        AH += b.astype(np.int64) * np.int64(hs)
    A1h = A1 >> np.uint64(32)
    A1l = A1 & np.uint64(0xFFFFFFFF)
    low = A1l << np.uint64(32)
    low2 = low + A0
    carry = (low2 < low).astype(np.uint64)
    res = AH.view(np.uint64) + A1h + carry + (low2 >> np.uint64(63))
    if sign_plane is not None:
        res += unpack(sign_plane).astype(np.uint64) << np.uint64(63)
    if sign_const:
        res += np.uint64(1 << 63)
    return res


def theta(res):
    return phase_units([(n, pl) for (_, _, n, pl) in res['zpow']], res['sign'], res['sign_const'])


def error(th):
    """signed error (int64, units 2^-64 turn) of a theta array against the official target"""
    tg, tl = targets()
    return (th - tg).view(np.int64)


def margin_stats(err):
    tg, tl = targets()
    used = np.abs(err).view(np.uint64)
    m = tl.astype(np.int64) - used.astype(np.int64)
    ratio = used.astype(np.float64) / np.maximum(tl.astype(np.float64), 1)
    i = int(np.argmin(m)); j = int(np.argmax(ratio))
    return dict(min_margin=int(m[i]), argmin_x=i + 1, n_fail=int((used > tl).sum()), worst_ratio=float(ratio[j]), worst_x=j + 1)


def final_state_ok(C, res):
    """x restored on the x register, every other qubit back to |0> (for all inputs)"""
    xs = x_planes(C.nq, C.xreg)          # compare only the NX real lanes (padding lanes of the last word are not inputs)
    ok = all(np.array_equal(unpack(res['Q_end'][q]), unpack(xs[q])) for q in C.xreg)
    scratch = [q for q in range(C.nq) if q not in C.xreg]
    dirty = [q for q in scratch if unpack(res['Q_end'][q]).any()]
    return ok, dirty


def same_theta(r0, r1):
    return bool(np.array_equal(theta(r0), theta(r1)))


def check(C, K=20, seed=1, p=0.5, verbose=True, focus=None):
    """outcome-independence: replay with all-0 outcomes and K random outcome vectors; the final phase (exact) must be
    identical for every x, and the final state must be clean.  focus: list of C.hmr positions forced to random
    (others 0) -- default all random.  Returns dict(ok, ...)."""
    t0 = time.time()
    r0 = replay(C)
    th0 = theta(r0)
    ok0, dirty0 = final_state_ok(C, r0)
    err0 = error(th0)
    ms = margin_stats(err0)
    out = dict(path=C.path, zero_branch=dict(state_ok=ok0, dirty=dirty0, **ms), K=K, n_diff_vectors=0, first_diff=None, texec=r0['texec'])
    del r0
    rng = np.random.default_rng(seed)
    texecs = []
    for kk in range(K):
        if focus is None:
            o = (rng.random(len(C.hmr)) < p).astype(np.uint8)
        else:
            o = np.zeros(len(C.hmr), dtype=np.uint8)
            o[list(focus)] = (rng.random(len(focus)) < p).astype(np.uint8)
        r = replay(C, outcomes=o)
        th = theta(r)
        ok, dirty = final_state_ok(C, r)
        texecs.append(r['texec'])
        if (not ok) or dirty or not np.array_equal(th, th0):
            out['n_diff_vectors'] += 1
            if out['first_diff'] is None:
                bad = np.flatnonzero(th != th0)
                out['first_diff'] = dict(vector=kk, n_x_differ=int(len(bad)), first_x=[int(v) + 1 for v in bad[:8]], state_ok=ok, dirty=dirty,
                                         outcome_ones=[int(i) for i in np.flatnonzero(o)][:40])
        del r, th
        if verbose and (kk + 1) % 10 == 0:
            print('  outcome vectors %d/%d  differing so far %d  %.0fs' % (kk + 1, K, out['n_diff_vectors'], time.time() - t0), flush=True)
    out['mean_texec_random'] = float(np.mean(texecs)) if texecs else None
    out['ok'] = ok0 and not dirty0 and out['n_diff_vectors'] == 0 and ms['n_fail'] == 0
    out['seconds'] = round(time.time() - t0, 1)
    return out


def pack(bits):
    """uint8/bool array of NX bits (x=1..NX) -> uint64 plane"""
    pk = np.packbits(np.asarray(bits).astype(np.uint8), bitorder='little')
    pad = np.zeros(W * 8, dtype=np.uint8); pad[:len(pk)] = pk
    return pad.view(np.uint64).copy()


def scan_lines(C, targets, outcomes=None):
    """find where a qubit equals one of the given functions of x.  targets: dict name -> uint64 plane (see pack()).
    Returns list of (op_index, lineno, qubit, name) for every executed op after which a modified qubit's plane equals a target
    (hash compare; padding lanes ignored).  Also checks the initial x bits.  Example: targets={'x<=255': pack(np.arange(1,NX+1)<=255)}"""
    rng = np.random.default_rng(12345)
    R = rng.integers(1, 2 ** 63, size=W, dtype=np.uint64) | np.uint64(1)
    vm = np.zeros(W * 64, dtype=bool); vm[:NX] = True
    vmask = pack(vm[:NX])
    vlast = np.uint64(vmask[-1])

    def h(plane):
        pl = plane.copy(); pl[-1] &= vlast
        return int((pl * R).sum(dtype=np.uint64))
    th = {h(pl): nm for nm, pl in targets.items()}
    hits = []

    def hook(k, qs, Q):
        for q in qs:
            nm = th.get(h(Q[q]))
            if nm is not None:
                hits.append((k, C.ops[k][0], q, nm))
    replay(C, outcomes=outcomes, hook=hook)
    return hits


def build_from_lines(lines, out_kmb):
    """lines: list of kickmix text lines (same format as str(circuit), e.g. parent text with edits).  Writes out_kmb
    (canonical .kmb) and returns its canonical SHA-256.  The text round trip is lossless (checked on the parent)."""
    import kickmix as km, hashlib
    tmp = out_kmb + '.tmp.kmx'
    with open(tmp, 'w', encoding='utf-8') as f:
        f.write('\n'.join(lines).rstrip('\n') + '\n')
    c = km.Circuit.from_file(tmp, format='kmx')
    os.remove(tmp)
    b = io.BytesIO(); c.to_file(b, format='kmb'); raw = b.getvalue()
    with open(out_kmb, 'wb') as f:
        f.write(raw)
    return hashlib.sha256(raw).hexdigest()


def estimate(C, chunks=12, wchunk=4096, seed=0, err=None):
    """Official-equivalent cost estimate WITHOUT the 200M-shot run: classical-only simulation with an independent random
    outcome vector per lane (3.1M lanes at chunks=12 -> std error ~0.005 Toffoli).  Margin/eps come from the exact
    all-x zero-branch phase error (pass err= to reuse).  Returns dict with toffoli_mean, t_base, n_rot, min_margin, TE, cost."""
    rng = np.random.default_rng(seed)
    TOF = ('CCX', 'CCZ', 'CSWAP')
    zc = {}
    for k, o in enumerate(C.ops):
        if o[1] == 'Z_POW':
            fr = Fraction(o[5], 1 << 127)
            zc[k] = 'c' if fr % Fraction(1, 2) == 0 else ('t' if fr % Fraction(1, 4) == 0 else 'r')
    rel = [(k, o) for k, o in enumerate(C.ops) if o[1] in ('HMR', 'BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1', 'PUSH_CONDITION',
                                                          'POP_CONDITION') or o[1] in TOF or o[1] == 'Z_POW']
    bc = np.bitwise_count
    tot = dict(tof=0, t=0, r=0)
    lanes = 0
    per_tof = {}
    for ch in range(chunks):
        B = np.zeros((C.nb + 8, wchunk), dtype=np.uint64)
        ones = np.full(wchunk, ALL)
        cur = ones
        stack = []
        for k, (ln, name, a, bb, cond, n) in rel:
            if name == 'PUSH_CONDITION':
                stack.append(cur); cur = cur & B[cond]; continue
            if name == 'POP_CONDITION':
                cur = stack.pop(); continue
            e = cur if cond < 0 else (cur & B[cond])
            if name in TOF:
                c_ = int(bc(e).sum()); tot['tof'] += c_
                per_tof[k] = per_tof.get(k, 0) + c_
            elif name == 'Z_POW':
                z = zc[k]
                if z == 't':
                    tot['t'] += int(bc(e).sum())
                elif z == 'r':
                    tot['r'] += int(bc(e).sum())
            elif name == 'HMR':
                r = rng.integers(0, 2 ** 64, size=wchunk, dtype=np.uint64) & e
                B[bb[0]] = (B[bb[0]] & ~e) | r
            elif name == 'BIT_INVERT':
                B[bb[0]] ^= e
            elif name == 'BIT_STORE0':
                B[bb[0]] &= ~e
            elif name == 'BIT_STORE1':
                B[bb[0]] |= e
        lanes += wchunk * 64
    out = dict(lanes=lanes, toffoli_mean=tot['tof'] / lanes, t_base=tot['t'] / lanes, n_rot=tot['r'] / lanes,
               static_toffoli=sum(1 for o in C.ops if o[1] in TOF))
    if err is None:
        r0 = replay(C); th0 = theta(r0); err = error(th0); out['state_ok'] = final_state_ok(C, r0)
        del r0
    ms = margin_stats(err)
    out.update(ms)
    nrot = out['n_rot']
    if nrot > 0 and ms['min_margin'] > 0:
        eps = math.pi * ms['min_margin'] / 2.0 ** 64 / nrot
        out['eps'] = eps
        tc = out['t_base'] + nrot * (0.56 * math.log2(1 / eps) + 5.3)
        out['TE'] = out['toffoli_mean'] + tc / 4
        out['cost'] = C.nq * out['TE']
    out['per_op_exec_prob'] = None
    out['_per_tof'] = {k: v / lanes for k, v in per_tof.items()}      # op index -> execution probability
    return out


if __name__ == '__main__':
    import argparse, json
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from heavy import heavy
    ap = argparse.ArgumentParser()
    ap.add_argument('circuit'); ap.add_argument('--k', type=int, default=20); ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--p', type=float, default=0.5); ap.add_argument('--out', default=None)
    a = ap.parse_args()
    with heavy('invsim.check ' + os.path.basename(a.circuit)):
        C = load(a.circuit)
        res = check(C, K=a.k, seed=a.seed, p=a.p)
    print(json.dumps(res, indent=1))
    if a.out:
        json.dump(res, open(a.out, 'w'), indent=1)
