# exact single-input replay (Python ints), same phase arithmetic as invsim/official (sum n/2^127 half-turns, round once)
import sys
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import invsim as S
M128 = (1 << 128) - 1
def run(C, x, ops=None, outcomes=None):
    ops = C.ops if ops is None else ops
    st = 0
    for i, q in enumerate(C.xreg):
        if (x >> i) & 1: st |= 1 << q
    B = {}
    cur = True; stack = []; tot = 0; sign = 0; sc = 0; hi = 0
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and B.get(cond, False); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        if not (cur and (cond < 0 or B.get(cond, False))):
            continue
        g = lambda q: (st >> q) & 1
        if name == 'X': st ^= 1 << a[0]
        elif name == 'CX':
            if g(a[0]): st ^= 1 << a[1]
        elif name == 'CCX':
            if g(a[0]) & g(a[1]): st ^= 1 << a[2]
        elif name == 'CCZ': sign ^= g(a[0]) & g(a[1]) & g(a[2])
        elif name == 'CSWAP':
            if g(a[0]) and g(a[1]) != g(a[2]): st ^= (1 << a[1]) | (1 << a[2])
        elif name == 'SWAP':
            if g(a[0]) != g(a[1]): st ^= (1 << a[0]) | (1 << a[1])
        elif name == 'Z': sign ^= g(a[0])
        elif name == 'CZ': sign ^= g(a[0]) & g(a[1])
        elif name == 'NEG': sc ^= 1
        elif name in ('HMR', 'R'):
            r = 0 if outcomes is None else outcomes.get(k, 0)
            if r: sign ^= g(a[0])
            st &= ~(1 << a[0])
            if name == 'HMR': B[bb[0]] = bool(r)
        elif name == 'BIT_INVERT': B[bb[0]] = not B.get(bb[0], False)
        elif name == 'BIT_STORE0': B[bb[0]] = False
        elif name == 'BIT_STORE1': B[bb[0]] = True
        elif name == 'Z_POW':
            if g(a[0]): tot = (tot + n) & ((1 << 129) - 1)
        else: raise RuntimeError(name)
    # half-turn units 2^-127 -> turn units 2^-64 : divide by 2^64 (half-turn = 2^63 units), round half up
    units = ((tot + (1 << 63)) >> 64) & ((1 << 64) - 1)
    units = (units + ((sign ^ sc) << 63)) & ((1 << 64) - 1)
    return st, units
