"""Group endpoints of the published interpolation grid by contraction v, symbolically."""
from fractions import Fraction
from pathlib import Path
from collections import Counter,defaultdict
import json,sys

def audit(folder):
    def data(key):
        return json.loads((folder/(key+'.json')).read_text())
    keys=data('patterns')['keys']
    assert keys==['m0_2','m1_2','rm0_2','rm1_2','bestrm0_2','bestrm1_2','e1_2','g0_2',
                  'follow0_0','follow0_1','follow0_2','bp0','tight235','near236','floor0','path3','path4']
    def axis(i):
        return tuple(Fraction(i==j) for j in range(9))
    def line(a,b,t):
        return tuple(x+t*(y-x) for x,y in zip(a,b))
    # dstep=0 during closepath: both endpoints for a given index have identical v.
    v=list(map(axis,[0,1,2,3,2,3,4,5,6,7,8]))
    # bp0 is the boundary mixing follow0_1 and follow0_2; t is a multiple of 2^-28.
    records=data('follow0')
    fit=min((r for r in records if r['e1']<.02 and r['estimate']<235e6),key=lambda x:x['e2'])
    assert (fit['start'],fit['end'])==(2,3)
    t=Fraction(fit['t'])
    assert (t*2**28).denominator==1
    v+=[line(v[9],v[10],t)]+[axis(-1)]*5
    groups=defaultdict(list)
    for item in data('samples'):
        for k,p in enumerate(item['data'],1):
            groups[line(v[item['i']],v[item['j']],Fraction(k,8))].append(p)
    # The extra sign-aligned interpolation starts at floor0, whose v remains zero.
    for j,k,*p in data('signs')['samples']:
        groups[line(v[14],v[j],Fraction(k,8))].append(p)
    points=[p for g in groups.values() for p in g]
    counts=Counter(p[-1] for p in points)
    accuracy=Counter(p[-1] for p in points if p[0]<.02)
    assert all(len({p[-1] for p in g})==1 for g in groups.values())
    variation=max(max(p[0] for p in g)-min(p[0] for p in g) for g in groups.values())
    assert variation<1.e-12
    by_cap={}
    for cap in [235_000_000,236_000_000]:
        matches={q:[p for p in g if p[0]<=.02 and p[2]<cap] for q,g in groups.items()}
        valid=[p for g in matches.values() for p in g]
        by_cap[cap]=dict(pass_e1=len(valid),symbolic_v_count=sum(bool(g) for g in matches.values()),
                         pass_both=sum(p[1]<=.02 for p in valid),
                         changed_rows=Counter(p[-1] for p in valid),best_e2=min(p[1] for p in valid))
    return dict(vertices=len(v),symbolic_dimension_upper=9,points=len(points),
                symbolic_v_count=len(groups),multiplicity=Counter(len(g) for g in groups.values()),
                e1_max_spread_within_group=variation,changed_rows=counts,
                pass_e1_by_changed_rows=accuracy,caps=by_cap)
if __name__=='__main__':
    print(json.dumps(audit(Path(sys.argv[1])),indent=2))

