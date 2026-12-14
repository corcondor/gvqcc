# Expected executed Toffoli count from the classical control flow only (data never changes control flow).
# Vectorised over R random outcome vectors.  Optionally force chosen HMR ops' outcome bits to 0, which is what the
# circuit would do if that debt were paid by separate Clifford gates.
import sys
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S

def expected_paid(C, force_zero=(), R=200000, seed=5):
    ops = C.ops; rng = np.random.default_rng(seed)
    B = np.zeros((C.nb + 8, R), bool); cur = np.ones(R, bool); stack = []
    fz = set(force_zero); tot = 0.0
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur & B[cond]; continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        ex = cur if cond < 0 else (cur & B[cond])
        if name in ('CCX', 'CCZ', 'CSWAP'):
            tot += ex.mean()
        elif name == 'HMR':
            if k in fz: val = np.zeros(R, bool)
            else: val = rng.random(R) < 0.5
            B[bb[0]] = np.where(ex, val, B[bb[0]])
        elif name == 'BIT_INVERT':
            B[bb[0]] = B[bb[0]] ^ ex
        elif name == 'BIT_STORE0':
            B[bb[0]] = B[bb[0]] & ~ex
        elif name == 'BIT_STORE1':
            B[bb[0]] = B[bb[0]] | ex
    return tot

if __name__ == '__main__':
    import json
    C = S.load('parent.kmb')
    base = expected_paid(C)
    print('baseline expected paid (MC) %.4f' % base)
    c = json.load(open('tspan/consumers.json'))
    out = []
    for r in c[:40]:
        k = r[0]
        e = expected_paid(C, force_zero=[k])
        out.append((k, r[1], r[2], base - e))
        print('debt op %5d b%-5d gated %6.3f  saving if paid by Cliffords: %7.4f' % (k, r[1], r[2], base - e), flush=True)
    json.dump(out, open('tspan/force0_savings.json', 'w'))
