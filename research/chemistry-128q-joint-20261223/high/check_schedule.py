"""Independently evaluate all arithmetic expressions and the ranks at each cut."""
from inner import *
import json
for k in [1,5,7,11]:
 d=json.loads((Path(__file__).resolve().parent/f'h89b{k}.1/schedule.json').read_text())
 S=d['ord_full']
 assert sorted(S)==list(range(94)) and d['min_m0']==31
 Z=[a^b for j,(a,b) in enumerate(zip(word(k),word(k-1))) if j%7<6]
 def lift(h):return sum(1<<a for i in ids(h)for a in d['rows'][i].values())
 P1,P2,P3=[lift(d['p%d_199'%j])for j in range(1,4)]
 x,y,z=addresses[4],addresses[5]^P2,addresses[6]^P3
 L=[0]*128
 for u in range(128):
    for r in d['rows']:
        for i,a in r.items():
            lo=int(i)
            assert lo==sum((t>>a&1)<<j for j,t in enumerate((x,y,z)))
            if lo and (u>>(lo-1)&1):L[u]|=1<<a
 assert len(bs([lift(v)for v in d['H_199']]))==137
 H=[lift(v) for v in d['U81_199']]
 for i,(a,b,w) in enumerate(d['U144_gates'],14):
    assert apply(H[:i],a)&apply(H[:i],b)==H[i]
 pairs=[(lift(d['hu_199'][i])^L[u],lift(d['hv_199'][i])^L[v])for i,(u,v,t)in enumerate(d['gates'])]
 for j,target in enumerate(Z):
    v=lift(d['coeff_H_199'][j])^L[d['coeff_L']>>(7*j)&127]
    for i,(a,b)in enumerate(pairs):
        if d['gates'][i][2]>>j&1:v^=a&b
    assert v==target
 base=H[:14]+addresses[4:7]
 controls=lambda I:[v for j in I for v in pairs[j]]
 A=H+[P2,P3,x,y,z,x&y,x&z,y&z,x&y&z]+controls(S[:31])
 assert rank(A)==98 and rank(A+controls(S[31:32]))==99
 peaks=[]
 for i in range(31,55):
    R=base+d['protect']+controls(S[i:])
    A.extend(pairs[S[i]])
    assert rank(A+R)==143
    peaks.append(rank(A)+rank(R)-143)
 assert max(peaks)==99 and rank(A)==143
 print(k, '1219 x 30 differences matched, ranks',peaks)
