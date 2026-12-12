"""Exact degree obstruction at the recovery cut, plus a rejected interpolant.
Original builder Syed Asad Ali. See NOTICE."""
from build import r
import sym,json
from itertools import combinations
from functools import reduce
from operator import and_
from packed import basis,solve
from solve import rare
def audit():
    s=sym.State()
    def state():
        assert all(not k for w in s.q for k in w)
        return [w.get(frozenset(),0) for w in s.q]
    s.apply(r[:15531]);q=state()
    J=[16,34,21,18,1,27,23,35]
    cells=[sym.ALL]
    for j in J:cells=[v&~q[j]for v in cells]+[v&q[j]for v in cells]
    cells=[v for v in cells if v]
    assert len(cells)==213
    def f(t):
        assert all((t&a) in [0,a]for a in cells)
        return sum(1<<k for k,a in enumerate(cells)if t&a)
    m=(1<<len(cells))-1
    L=[f(q[x])for x in J];y=f(q[7]);h=f(q[9])
    assert y==m^L[0]^L[2]^L[6]^L[7]^(L[6]&L[1])^(L[6]&L[7])^(L[1]&L[7])
    # q16 is inverted at 15567. q7 at 15570 equals q7(old)+q21+q16(old).
    V=L[0]^L[2]^y
    F=m^L[1]^L[3]^((m^L[0])&L[2])^((L[2]^m^L[0])&V)
    s.apply(r[15531:15570]);p=state()
    assert F==f(sym.ALL^p[34]^p[18]^(p[16]&p[21])^((p[16]^p[21])&p[7]))
    def degrees(X):
        vals=[];ranks=[];solved={}
        for d in range(8):
            vals.extend(reduce(and_,[X[k]for k in v],m) for v in combinations(range(len(X)),d))
            B=basis(vals);ranks.append(len(B))
            for tag,t in [('q9',h),('b1180_sign',F),('joint',h^F)]:
                if solve(B,t)!=None:solved.setdefault(tag,d)
        return dict(ranks=ranks,degrees=solved)
    a=degrees(L);b=degrees(L+[y])
    assert a['degrees']=={'q9':7,'joint':7,'b1180_sign':3}
    assert b['degrees']=={'q9':6,'joint':6,'b1180_sign':2}
    s.apply(r[15570:15797]);q=state()
    diff=q[7]^q[14]^q[24]^q[30]^(q[8]&q[11])^(q[8]&q[24])^(q[11]&q[14])^(q[20]&q[24])
    s.apply(r[15797:16133]);q=state()
    diff^=q[9]&q[11]
    errs=[]
    while diff:
        errs.append((diff&-diff).bit_length())
        diff&=diff-1
    assert errs==rare
    return dict(inputs=sym.N,cut=15531,variables=J,patterns=len(cells),without_q7=a,with_q7=b,
                separate_rejected_interpolation_15797=errs)
if __name__=='__main__':print(json.dumps(audit(),indent=2))
