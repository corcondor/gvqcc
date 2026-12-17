# fsim.py -- light forward simulator for the fwd_isqrt lane (classical bit values only; phase ignored).
# Bit values in the forward region are outcome independent (conditional blocks only hold Z/CZ and self-cancelling X/CX);
# HMR resets the target to 0.  Two engines:
#   sample engine: uint8 arrays over a chosen list of x (cheap, no lock needed for small samples)
#   full engine  : bit-sliced uint64 planes over all 3,133,452 x (use inside heavy()).
import sys
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S

PARENT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb'
NX = S.NX


def load(path=PARENT):
    return S.load(path)


def init_sample(C, xs):
    xs = np.asarray(xs, dtype=np.int64)
    st = np.zeros((C.nq, len(xs)), dtype=np.uint8)
    for i, q in enumerate(C.xreg):
        st[q] = (xs >> i) & 1
    return st


def run_sample(C, st, a, b, snaps=(), ignore_cond=True, outcomes=None, on_op=None):
    """apply ops [a,b) to state st (modified in place).  snaps: op indices k -> copy of state BEFORE op k.
    Conditional ops (cond>=0 or inside PUSH_CONDITION) are skipped when ignore_cond (all-0 outcomes)."""
    out = {}
    snapset = set(snaps)
    depth = 0
    for k in range(a, b):
        if k in snapset:
            out[k] = st.copy()
        ln, name, q, bb, cond, n = C.ops[k]
        if name == 'PUSH_CONDITION':
            depth += 1; continue
        if name == 'POP_CONDITION':
            depth -= 1; continue
        if depth > 0 or cond >= 0:
            continue                       # all-zero outcome branch
        if name == 'X':
            st[q[0]] ^= 1
        elif name == 'CX':
            st[q[1]] ^= st[q[0]]
        elif name == 'CCX':
            st[q[2]] ^= st[q[0]] & st[q[1]]
        elif name == 'CSWAP':
            d = (st[q[1]] ^ st[q[2]]) & st[q[0]]
            st[q[1]] ^= d; st[q[2]] ^= d
        elif name == 'SWAP':
            t = st[q[0]].copy(); st[q[0]] = st[q[1]]; st[q[1]] = t
        elif name in ('HMR', 'R'):
            st[q[0]] = 0
        if on_op is not None:
            on_op(k, st)
    if b in snapset:
        out[b] = st.copy()
    return out


def run_full(C, a, b, Q=None, snaps=(), snap_qubits=None):
    """bit-sliced full-domain run of ops [a,b) (all-zero outcomes).  Returns (Q, snaps) where snaps[k] =
    dict qubit -> uint64 plane copy (only snap_qubits, default all)."""
    ALL = S.ALL
    if Q is None:
        Q = S.x_planes(C.nq, C.xreg)
    out = {}
    snapset = set(snaps)
    depth = 0
    sq = list(range(C.nq)) if snap_qubits is None else list(snap_qubits)
    for k in range(a, b):
        if k in snapset:
            out[k] = {q: Q[q].copy() for q in sq}
        ln, name, q, bb, cond, n = C.ops[k]
        if name == 'PUSH_CONDITION':
            depth += 1; continue
        if name == 'POP_CONDITION':
            depth -= 1; continue
        if depth > 0 or cond >= 0:
            continue
        if name == 'X':
            Q[q[0]] ^= ALL
        elif name == 'CX':
            Q[q[1]] ^= Q[q[0]]
        elif name == 'CCX':
            Q[q[2]] ^= Q[q[0]] & Q[q[1]]
        elif name == 'CSWAP':
            d = (Q[q[1]] ^ Q[q[2]]) & Q[q[0]]
            Q[q[1]] ^= d; Q[q[2]] ^= d
        elif name == 'SWAP':
            t = Q[q[0]].copy(); Q[q[0]] = Q[q[1]]; Q[q[1]] = t
        elif name in ('HMR', 'R'):
            Q[q[0]] = 0
    if b in snapset:
        out[b] = {q: Q[q].copy() for q in sq}
    return Q, out


def quantities(xs):
    """reference arithmetic quantities for x (int64 array)."""
    xs = np.asarray(xs, dtype=np.int64)
    e = np.floor(np.log2(xs.astype(np.float64))).astype(np.int64)
    # fix float rounding
    e = np.where((1 << (e + 1)) <= xs, e + 1, e)
    e = np.where((1 << e) > xs, e - 1, e)
    s = e // 2                              # exponent class (pairs)
    k = 10 - s                              # left shift in pairs to normalize into [2^20, 2^22)
    N = xs << (2 * k)
    return dict(e=e, s=s, k=k, N=N)


def isqrt_arr(v):
    v = np.asarray(v, dtype=np.int64)
    r = np.floor(np.sqrt(v.astype(np.float64))).astype(np.int64)
    r = np.where(r * r > v, r - 1, r)
    r = np.where((r + 1) * (r + 1) <= v, r + 1, r)
    return r
