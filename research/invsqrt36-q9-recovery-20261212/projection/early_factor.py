"""Reconstruct and verify the single conditional CCZ identity on the 191 reachable words."""
from early import b534,mask6,HERE
from itertools import combinations
from functools import reduce
from operator import xor
import json
def check():
    ctrl = b534.T[11034]
    P = json.loads((HERE / 'd5plan.json').read_text())['P']
    H = lambda k:mask6(reduce(xor,(v for i,v in enumerate(P) if k>>i&1)))
    V=b534.GF2()
    V.extend(0,ctrl|{30:H(11)})
    for t,w in b534.T.items():
        if 11034<=t<=11951:V.extend(t,w)
    target=H(5)
    assert V.answer(target) is None
    # Use sparse factors with disjoint supports. Once the first two are fixed,
    # the third factor enters linearly modulo the freely correctable space.
    keys=(35,16,34,21,18,1,27,7)
    pairs=list(combinations(keys,2))
    def mask(s):return reduce(xor,(ctrl[k] for k in s))
    results=[]; checked=0
    for u,v in combinations(pairs,2):
        if not set(u).isdisjoint(v):continue
        uv=mask(u)&mask(v)
        w=[k for k in keys if k not in u+v]
        for z in combinations(w,3):
            checked+=1
            if V.answer(target^(uv&mask(z))) is not None:results.append((u,v,z))
    factors=((16,18),(1,27),(35,34,7))
    assert factors in results
    corr=V.answer(target^(mask(factors[0])&mask(factors[1])&mask(factors[2])))
    return dict(status='PASS',rows=len(b534.W),free_rank=len(V.b),free_without_cubic=False,
                model='XOR factors on disjoint subsets of the eight controls, sizes 2,2,3',
                tested=checked,solved=len(results),selected=factors,corrections_by_cut=corr,
                b2713_probability=0.5,expected_paid=0.5)
if __name__=='__main__':print(json.dumps(check(),indent=2))
