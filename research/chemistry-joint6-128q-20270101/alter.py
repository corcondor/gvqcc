"""Solve exact full-address product lifts in the current physical basis."""
from hyper import *
from itertools import combinations
def lifts(k,s,src,min_gate,exclude=()):
 A,D,S=trace(k,src)
 q=D[:46]+[0]*82
 patches={};log=[]
 ix=0
 for line,text in enumerate(s[:A[-1][0]+1]):
  op,*words=text.split()
  if op not in ('X','CX','CCX'):continue
  r=[int(x[1:]) for x in words]
  if op=='CX':q[r[1]]^=q[r[0]];continue
  if op=='X':q[r[0]]^=M;continue
  i,j,t=r
  assert q[t]==0 and A[ix][0]==line
  if ix>=min_gate and ix not in exclude:
   choices=[]
   for u,v in [(i,j),(j,i)]:
    wires=[w for w in range(t) if w in [*range(11),17,24,31,38,45] or w>=46]+[-1]
    X=[q[w] if w!=-1 else M for w in wires]
    n=len(X);B=basis(X)
    assert len(B)==n
    # avoid rewriting the wire being shifted, and skip trivial products
    Z=[w for w in wires if w!=u]
    kern=null(X+[(q[w] if w!=-1 else M)&q[v] for w in Z])
    if len(kern)<=2:continue
    cand=set(kern)
    for a,b in combinations(kern,2):cand.add(a^b)
    for c in sorted(cand):
     cut=c>>n;fix=c&((1<<n)-1)
     a=[Z[b] for b in inds(cut)];d=[wires[b] for b in inds(fix)]
     if not any(w>=46 for w in a):continue
     z=mult(X,red(B,q[u])[1])
     for w in a:z^=q[w] if w!=-1 else M
     if z in [q[u],q[u]^M,q[u]^q[v],q[u]^q[v]^M]:continue
     assert (z&q[v])^mult(X,fix)==q[u]&q[v]
     def shift(ww,target):return [f'CX q{b} q{target}' if b!=-1 else f'X q{target}' for b in ww]
     block=shift(a,u)+[text]+shift(a,u)[::-1]+shift(d,t)
     choices.append((not d,len(block),block,ix,a,d))
   if choices:
    _,_,patch,idx,shift,repair=min(choices)
    patches[line]=patch
    log.append(dict(index=idx,shift=shift,fix=repair,code=patch))
  ix+=1;q[t]=q[i]&q[j]
 return [l for j,x in enumerate(s) for l in patches.get(j,[x])],log
