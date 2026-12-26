"""Row-dependent reversal of any disjoint collection of low column pairs."""
from inner import *
from itertools import combinations
import json
def match(L):
    if not L:
        yield ()
        return
    a,*rest=L
    yield from match(rest)
    for i,b in enumerate(rest):
        for p in match(rest[:i]+rest[i+1:]):
            yield ((a,b),)+p
def test(k):
    words=[a^b for j,(a,b)in enumerate(zip(word(k),word(k-1))) if j%7<6]
    rows=[[sum(((v>>(((r>>4)<<7)+(l<<4)+(r&15)))&1)<<j for j,v in enumerate(words)) for l in range(8)]for r in range(128)]
    A=[1<<210 | sum((x^row[0])<<(30*i)for i,x in enumerate(row[1:])) for row in rows]
    assert rank(A)==128
    mx=(1<<30)-1
    D={(a,b):[((row[a]^row[b])*(((1<<210)-1)//mx ^ (1<<(30*(b-1))) if a==0 else (1<<(30*(a-1)))^(1<<(30*(b-1)))))for row in rows] for a,b in combinations(range(8),2)}
    res=[];summary={}
    for p in match(list(range(8))):
        if not p:continue
        # Necessary condition: XOR of A indexed by S lies in span of all differences.
        B={};d=[XX(entries) for entries in zip(*(D[t]for t in p))]
        for w in d:add(B,w)
        ker=[]
        for i,v in enumerate(A):
            r,y=add(B,v,1<<i)
            if not r:ker.append(y)
        s=summary.setdefault(len(p),[0,0,0,0])
        s[0]+=1;s[1]=max(s[1],len(ker))
        for j in range(1,1<<len(ker)):
            S=apply(ker,j)
            # Exact condition for this S: only rows belonging to S can change the sum.
            s[2]+=1;T=list(ids(S))
            r,y=red(bs([d[i]for i in T]),apply(A,S))
            if r:continue
            s[3]+=1
            Y=sum(1<<T[i]for i in ids(y))
            rr=rank([x^(q if Y>>i&1 else 0)for i,(x,q) in enumerate(zip(A,d))])
            assert rr<128 and not Y&~S
            res.append(dict(pairs=p,swapped=hex(Y),dependence=hex(S),rank=rr))
    return dict(bank=k,summary=summary,solutions=res)
if __name__=='__main__':
    out=[]
    for k in [1,5,7,11,0]:
        a=test(k);print(k,a['summary'],file=sys.stderr,flush=True);out.append(a)
    print(json.dumps(out,indent=2))
