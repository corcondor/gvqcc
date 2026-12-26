"""Exact ablation of the four supplementary mixed products on all 4-point rows."""
import json
from inner import *

HERE = Path(__file__).resolve().parent.parent
def tensor(u,t):
    return sum(u<<(7*j) for j in ids(t))
def image(columns,x):
    return sum(((c&x).bit_count()&1)<<j for j,c in enumerate(columns))
def trans(rows,n):
    return [sum(((r>>j)&1)<<i for i,r in enumerate(rows))for j in range(n)]
def counts(G,rows,F,Y):
    W=[tensor(w,t)for u,v,t in G for w in (u,v)]
    assert rank(W)==188
    B=bs(W)
    def diff(row):
        y=Y[row[0]]
        return XX(tensor(1<<(l-1),Y[a]^y)for l,a in row.items() if l)
    m0=diff(rows[0])
    L=m0^XX(tensor(u&v,t)for u,v,t in G)
    C=[];Z=[];T=[g[2] for g in G]
    for row in rows[:135]:
        r,comb=red(B,m0^diff(row))
        assert not r
        C.append(comb)
        Z.append(Y[row[0]]^XX(T[i]for i in range(94)if comb>>(2*i)&3==3))
    H=trans(C,188)[1::2]
    low=sum(7<<(7*i) for i in range(30))
    def conditions(i):
        return (F[i]<<210) | (XX(tensor(v,t) for j,(u,v,t)in enumerate(G) if C[i]>>(2*j+1)&1)&low)
    linear=[conditions(i) for i in range(135)]
    A=bs(linear)
    free=null(linear)
    assert len(free)==31
    K=orth(trans(F[:135],14)+H,135)
    assert all(apply(linear,k)==0 for k in K)
    Bk=bs(K);R=[]
    for v in free:
        if add(Bk,v)[0]:R.append(v)
    def output(x):
        z=apply(C,x)
        return apply(Z,x)^XX(T[i] for i in range(94) if (z>>(2*i))&3==3)
    out=[]
    for i in range(135,144):
        row=rows[i]
        r,x=red(A,(F[i]<<210)|((diff(row)^L)&low))
        if r:
            out.append(0)
            continue
        n=0
        for m in range(1<<len(R)):
            base=x^apply(R,m)
            z=output(base)
            P=bs([output(base^k)^z for k in K])
            if not red(P,z^Y[row[0]])[0]:
                n+=1<<(len(K)-len(P))
        out.append(n)
    return out,W
def compare(k):
    D=json.loads((HERE/'certificates'/f'bank{k}.json').read_text())
    G=json.loads((HERE/'p22'/f'bank{k}.json').read_text())['gates']
    rows=[{int(l):a for l,a in d.items()} for d in D['rows']]
    w=word(k);tags=[w[7*i+5]^w[7*i+6] for i in range(5)]
    assert tags==[addresses[i]&addresses[j] for i,j in [(1,0),(2,0),(2,1),(3,0),(3,1)]]
    F=trans(D['fix14_199'],199)
    Y=trans([x^y for i,(x,y) in enumerate(zip(w,word(k-1))) if i%7<6],N)
    before,W=counts(G,rows,F,Y)
    after,V=counts(D['gates'],rows,F,Y)
    assert rank(W+V)==188 and all(after)
    return dict(bank=k,changed=sum(g not in G for g in D['gates']),union_rank=rank(W+V),
                rows=list(range(135,144)),initial_counts=before,adopted_counts=after)
if __name__=='__main__':
    print(json.dumps([compare(k)for k in (1,5,7,11)],indent=2))
