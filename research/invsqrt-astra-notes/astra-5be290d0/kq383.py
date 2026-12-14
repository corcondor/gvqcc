from kq380 import *
from collections import Counter
B=[i,o,j,h^I,z,r,b,c,d,e,J,M]
def fit(T,F,S):
    mat={}
    for j0,u in enumerate(S):
        reduce_gf2(mat,u&T,1<<j0,True)
    q,w=reduce_gf2(mat,T&F)
    return None if q else w
def factors(T,U,first=True,S=B):
    mat={};labels=[]
    for j0,u in enumerate(S):
        if reduce_gf2(mat,u&T,0,True)[0]:labels.append(j0)
    vals=span([S[k]&T for k in labels])
    for k,t in enumerate(vals):
        if t==T or not t:continue
        if first:
            if U&(T^t):continue
            rem=0
        else:
            rem=fit(T^t,U,S)
            if rem is None:continue
        yield sum(1<<x for j0,x in enumerate(labels)if k>>j0&1),rem,t
def tryP(T,U,S=B):
    counts=Counter()
    for a,_,ta in factors(T,U,S=S):
        counts[1]+=1
        for b,ta0,tb in factors(ta,U,False,S=S):
            counts[2]+=1
            for c,x,tc in factors(tb,U,False,S=S):
                counts[3]+=1
                f=fit(tc,U,S)
                if f is not None:
                    sol=(a,b,c,ta0,ta0^x,x^f)
                    print('FOUND',sol,counts,flush=True);return sol
    print('not found',counts,flush=True)
if __name__=='__main__':
    print('initial',[(k,t.bit_count())for k,m,t in factors(CP,g3)])
    tryP(CP,g3)

