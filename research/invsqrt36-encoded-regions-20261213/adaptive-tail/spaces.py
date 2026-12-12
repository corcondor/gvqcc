from fastdp import *
import sys
zz=[1<<i for i in range(9)]
@cache(None)
def products(V):
  return {red(V,prod(a,b)):(a,b) for a,b in combinations(span(V),2) if red(V,prod(a,b))}
@cache(None)
def lifts(V):
    p=products(V);out={}
    for t in zz:
        k=red(V,t)
        if k in p:out[rref(V+(t,))]=(t,p[k])
    return out
@cache(None)
def down(V):
 S=span(V)
 ret={}
 for U,x in drops(V):
    vs=span(U)
    if rref([y for y in D+list(V) if y in vs])==U:ret[U]=x
 return ret
D=[*zz,257,130,40,273,146,56,144,272,17,18,24,48]
@cache(None)
def ff(V,n):
    if not V:return f(V)
    Q=qspace(V)
    H=span([1<<j for j in range(9) if 1<<j not in [1<<(w.bit_length()-1) for w in Q]])
    ans={}
    for U,x in down(V).items():
        sub=ff(U,n); q=qspace(U)
        shifts=span(rref([red(q,w) for w in Q if red(q,w)])); d=red(q,x)
        for t in H:
            for s in shifts:
                u=red(q,t)^s
                C=(sub[u][0]+sub[u^d][0])/2
                if t not in ans or ans[t][0]>C:ans[t]=(C,('drop',x,U,s,u,u^d))
    if n:
     for U,(x,p) in lifts(V).items():
        sub=ff(U,n-1);q=qspace(U)
        for t in H:
            v=red(q,t);C=sub[v][0]+1
            if t not in ans or ans[t][0]>C:ans[t]=(C,('gen',x,p,U,v))
    for v,(c,p) in costs(V).items():
        if c>8:continue
        for w,(k,prev) in ans.copy().items():
            if w^v not in ans or ans[w^v][0]>k+c:ans[w^v]=(k+c,('then',p,prev))
    return ans
def report(V,n,t=0,depth=0,maxdepth=4):
 if depth>maxdepth:return
 a,z=ff(V,n)[t]
 print(' '*depth,V,n,t,a,z,flush=True)
 while z[0]=='then':z=z[2]
 if z[0]=='drop':
  _,x,U,s,u,v=z
  report(U,n,u,depth+1,maxdepth)
  if v!=u:report(U,n,v,depth+1,maxdepth)
 if z[0]=='gen':_,x,p,U,v=z;report(U,n-1,v,depth+1,maxdepth)
for n in [0,1]:
 starts={rref(A0+(x,y)):(x,y) for x in products(A0) for y in products(rref(A0+(x,))) }
 for U,(x,y) in sorted(starts.items(),key=lambda p:sum(w.bit_count() for w in p[0])):
   print(n,U,(x,y),ff(U,n)[0],ff.cache_info(),flush=True)
