from samplelev import *
from build import s,raw,sym,vals
import numpy as np
Z=[1023,341,68,4]
def gen(V):
 w=span(V)
 return {rref(V+[prod(a,b)]):(a,b,prod(a,b))for a,b in combinations(w,2)if prod(a,b) not in w}
def families():
 return {b:(g,h)for a,g in gen(Z).items() for b,h in gen(list(a)).items() if 512 in span(b)}
def test():
 st=sym.State();st.apply(s[:19598]);ref=st.fork();ref.apply(s[19598:19919],True)
 base=st.fork()
 # Linearity in the choice of replacing q9 and q25 by their complements together,
 # on each selector level separately. Compare only real output data, not q9 and q25.
 for i in (9,25):base.q[i]=sym.add(base.q[i],sym.ONE)
 base.apply(s[19598:19919],True)
 diffs={j:sym.add(ref.q[j],base.q[j]) for j in range(36) if j not in [9,25] and ref.q[j]!=base.q[j]}
 def levels(diff):
    mask=0
    for v in diff.values():mask|=v
    return [i for i in range(11) if (mask&((1<<min(sym.N,4**(i+1)-1))-1))>>(4**i-1)]
 bad={j:levels(d) for j,d in diffs.items()};sig={str(list(j)):levels({j:v})for j,v in sym.add(ref.sign,base.sign).items()}
 print(bad,sig)
 dcare=sum(1<<j for j in set(sum(bad.values(),[])))
 pcare=sum(1<<j for j in set(sum(sig.values(),[])))
 opts=[]
 for b,(g,h) in families().items():
    alt=[w for w in span(b) if not tolev(w^60)&dcare]
    print(b,len(alt),[w for w in alt if not tolev(w^60)&pcare])
    if alt:opts.append(list(b))
 return dict(output_sensitivity=bad,phase_sensitivity=sig,data_valid=opts)
if __name__=='__main__':test()
