"""Compute the unbounded-space cost of low data steering with two selector families."""
from gl2 import *
from bench import red
import json
def target():
    K=sets()[0]
    assert K==sets()[1]
    gate=[x for i,x in list(control())[8:11]]
    M=[]
    for i,domain in enumerate(K):
        m=[act([k if (tolev(gate[j])>>i)&1 else 0 for j,k in enumerate([3,2,1])],x) for x in domain]
        M.append(m)
    return M
def check3(V,M):
    a=2047;b=(2047-1)<<11
    H=(a,b)
    O=tuple(sum((int(x[k])>>j&1)<<(i+11*(k-1))for i,x in enumerate(M) for k in (1,2) if k<len(x)) for j in (0,1))
    opts=span([tolev(w)for w in V])
    masks=[x|x<<11 for x in opts[1:]]
    def extend(S,G):
        W=span(S)
        return {red(S,y&x):(x&2047,y) for x in masks for y in W[1:] if (z:=red(S,y&x)) and (not G or not red(G,z))}
    T=rref(H+O);assert len(T)==4
    count=[0]*4
    def go(S,t):
        count[t]+=1
        G=rref(S+O)
        if S==G:return []
        if t==3:return
        cand=extend(S,G if len(G)-len(S)==3-t else None)
        for z,k in cand.items():
            r=go(rref(S+(z,)),t+1)
            if r is not None:return [(z,k)]+r
    sol=go(rref(H),0)
    return [count,sol]
def odd(M):
    return sum((int(len(x)==4 and sum(u>v for u,v in combinations(x[1:],2))%2))<<i for i,x in enumerate(M))
if __name__=='__main__':
 M=target(); print(M,odd(M),flush=True)
 for V in [F,G,(512,*A0)]:
    print(V,check3(V,M),flush=True)
