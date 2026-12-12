"""Exact histogram of actual paid gates for this suffix, from its physical KMB.
Check against a closed-form count with a dummy coin on a disabled branch."""
from itertools import product
from collections import Counter
from math import comb
import kickmix,json
def hist(name,mets):
 tape=str(kickmix.Circuit.from_file(name)).splitlines()[23+19386:-26]
 H=Counter()
 for v in product([0,1],repeat=len(mets)):
  ms=dict(zip(mets,v));values={};stack=[1];p=0
  for row in tape:
   op,_,bit=row.partition(' if ')
   o,*a=op.split()
   pred=stack[-1] and (not bit or values.get(int(bit[1:]),0))
   if o=='PUSH_CONDITION':stack.append(pred);continue
   if o=='POP_CONDITION':stack.pop();continue
   if not pred:continue
   if o=='BIT_INVERT':
    t=int(a[-1][1:]);values[t]=1-values.get(t,0)
   if o=='HMR':
    t=int(a[-1][1:]);values[t]=ms.get(t,0)
   if o in ['CCX','CSWAP','CCZ']:
    assert not bit or int(bit[1:])in ms
    p+=1
  if len(v)==8:
   a,b,c,d,e,g,h,j=v
   assert p==33+a+b+2*c+d+c*(e+g)+(1-c)*(3*e+(1-e)*d)+h+3*j+(1-j)*a
  else:assert p==35+sum(v)
  H[p]+=1
 return dict(bins=dict(sorted(H.items())),denominator=sum(H.values()),mean=sum(k*v for k,v in H.items())/sum(H.values()),static=sum(r.split()[0]in ['CCX','CSWAP','CCZ']for r in tape))
a=hist('flex36.kmb',list(range(1619,1628)))
b=hist('double36.kmb',[2410,1620,2412,2413,2414,2415,1625,2417])
assert max(a['bins'])==max(b['bins'])==44 and a['mean']-b['mean']==0.375
print(json.dumps(dict(parent=a,double36=b),indent=2))
