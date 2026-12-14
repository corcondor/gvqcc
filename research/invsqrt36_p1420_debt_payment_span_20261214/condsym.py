# condsym.py -- exact symbolic execution conditions over measurement coins (ANF over GF(2)).
# Every HMR creates a fresh fair coin c_k (k = op index).  Classical bits are ANF polynomials in coins.
# Output: cond.json  {op_index: {"p": exact probability as "num/den", "anf": [[coins...],...]}} for every Toffoli-class op with p<1,
# plus per-op condition for all ops that are conditional (compact).
import sys, json, itertools, collections
from fractions import Fraction
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import invsim as S
C = S.load('parent.kmb')
ONE = frozenset([frozenset()])
ZERO = frozenset()
def xor(a, b):
    return frozenset(a ^ b)
def mul(a, b):
    out = set()
    for m1 in a:
        for m2 in b:
            m = m1 | m2
            if m in out: out.remove(m)
            else: out.add(m)
    return frozenset(out)
def prob(p):
    vs = sorted(set().union(*p)) if p else []
    if not p: return Fraction(0)
    if p == ONE: return Fraction(1)
    if len(vs) > 22: return None
    cnt = 0
    for bits in itertools.product((0, 1), repeat=len(vs)):
        val = dict(zip(vs, bits)); s = 0
        for m in p:
            if all(val[v] for v in m): s ^= 1
        cnt += s
    return Fraction(cnt, 2 ** len(vs))
bits = collections.defaultdict(lambda: ZERO)
stack = []
cur = ONE
TOF = ('CCX', 'CCZ', 'CSWAP')
out = {}
allcond = {}
for k, (ln, name, q, b, cond, n) in enumerate(C.ops):
    if name == 'PUSH_CONDITION':
        stack.append(cur); cur = mul(cur, bits[cond]); continue
    if name == 'POP_CONDITION':
        cur = stack.pop(); continue
    e = cur if cond < 0 else mul(cur, bits[cond])
    if name == 'HMR':
        # outcome is a fresh coin, only meaningful when executed; store coin * e + old*(1+e)
        coin = frozenset([frozenset([k])])
        bits[b[0]] = xor(mul(coin, e), mul(bits[b[0]], xor(ONE, e)))
    elif name == 'BIT_INVERT':
        bits[b[0]] = xor(bits[b[0]], e)
    elif name == 'BIT_STORE0':
        bits[b[0]] = mul(bits[b[0]], xor(ONE, e))
    elif name == 'BIT_STORE1':
        bits[b[0]] = xor(mul(bits[b[0]], xor(ONE, e)), e)
    if e != ONE:
        allcond[k] = e
    if name in TOF and e != ONE:
        p = prob(e)
        out[k] = dict(p=str(p), nmon=len(e), nvar=len(set().union(*e)) if e else 0, anf=[sorted(m) for m in sorted(e, key=lambda m: (len(m), sorted(m)))][:12])
json.dump(out, open('cond_tof.json', 'w'))
tot = sum(Fraction(v['p']) for v in out.values())
print('conditional toffolis', len(out), 'expected paid from them', float(tot), tot)
static_uncond = sum(1 for k, o in enumerate(C.ops) if o[1] in TOF and k not in out)
print('unconditional toffolis', static_uncond, 'total expected', float(tot + static_uncond))
pc = collections.Counter(v['p'] for v in out.values())
print(sorted(pc.items(), key=lambda t: -float(Fraction(t[0])) * t[1]))
# structure: by number of monomials / variables
st = collections.Counter((v['nmon'], v['nvar']) for v in out.values())
print('(nmon,nvar) histogram', sorted(st.items()))
