# Sampled exact trace of the parent's forward pass (zero outcomes; forward bit values do not depend on outcomes).
# Stores the full state at T0 and the value of every modified wire for every op in [T0, T1) so any intermediate
# state can be rebuilt offline without another replay.  NS = 65,536 inputs (all x<=4096 + random), light (<100 MB).
import sys, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy

OUT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul/trace_%s.npz'
T0 = int(sys.argv[1]) if len(sys.argv) > 1 else 3400
T1 = int(sys.argv[2]) if len(sys.argv) > 2 else 5000
tag = sys.argv[3] if len(sys.argv) > 3 else 'fwd'
NS = 65536


def pack(bits):
    return np.packbits(bits.astype(np.uint8), bitorder='little').view(np.uint64)


rng = np.random.default_rng(2024)
xs = np.concatenate([np.arange(1, 4097), rng.choice(np.arange(4097, S.NX + 1), NS - 4096, replace=False)])
xs = np.sort(xs).astype(np.uint64)
t0 = time.time()
with heavy('fwd_tablemul trace'):
    C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb')
    ops = C.ops
    NW = NS // 64
    ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
    Q = np.zeros((C.nq, NW), np.uint64)
    for i, q in enumerate(C.xreg):
        Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True
    st0 = None; mods = []; mk = []; mw = []
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if k == T0:
            st0 = Q.copy()
        if k >= T1:
            break
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        if not (cur and (cond < 0 or bool(B[cond]))):
            continue
        tg = []
        if name == 'HMR' or name == 'R':
            Q[a[0]] = 0; tg = [a[0]]
            if name == 'HMR':
                B[bb[0]] = False
        elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
        elif name == 'BIT_STORE0': B[bb[0]] = False
        elif name == 'BIT_STORE1': B[bb[0]] = True
        elif name == 'X': Q[a[0]] ^= ALL; tg = [a[0]]
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]; tg = [a[1]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]; tg = [a[2]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d; tg = [a[1], a[2]]
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t; tg = [a[0], a[1]]
        if k >= T0:
            for q in tg:
                mk.append(k); mw.append(q); mods.append(Q[q].copy())
    np.savez_compressed(OUT % tag, xs=xs, st0=st0, T0=T0, T1=T1, mk=np.array(mk), mw=np.array(mw),
                        mods=np.array(mods) if mods else np.zeros((0, NW), np.uint64), stend=Q)
print('done %.1fs, %d mods' % (time.time() - t0, len(mods)))
