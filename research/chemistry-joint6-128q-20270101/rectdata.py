from hyper import *
from functools import lru_cache
def pack76(x):
 return sum((x>>(16*i)&1)<<i for i in range(76))
@lru_cache(maxsize=8192)
def rect(w):
 ref=pack76(w)
 return [(t^( (1<<76)-1 if t&1 else 0)) for j in range(16) for t in [ref^pack76(w>>j)]]
def dataset(k):
 lines,g,cut,err,w,cs,cols,inv,out,targets,C,V=shape('new',k,-1)
 lo=[r for r in range(1,16) if all(rect(u)[r]==0 for u in V)]
 assert len(lo)==12
 assert all(not rect(z)[r] for _,_,a,b in g for z in (a,b) for r in lo)
 with open(f'pilot{k}.in','w') as f:
  print(len(g),file=f)
  for _,_,a,b in g:
   x=sum(((a&b)>>(16*i+c)&1)<<(13*i+j) for i in range(76) for j,c in enumerate([0]+lo))
   print(*[(x>>(64*i))&((1<<64)-1) for i in range(16)],file=f)
 A=[ [rect(a&b)[r] for r in lo] for _,_,a,b in g]
 rank=len(basis([sum(x<<(76*i) for i,x in enumerate(row)) for row in A]))
 print(k,len(g),rank,lo,flush=True)
 assert rank==len(g)
 with open(f'rect{k}.in','w') as f:
  print(len(g),file=f)
  for t,row in zip(out,A):
   print(t,*[z for x in row for z in (x&((1<<64)-1),x>>64)],file=f)
if __name__=='__main__':
 for k in [8,9,13,14,2,3,4,6,10,12]:dataset(k)
