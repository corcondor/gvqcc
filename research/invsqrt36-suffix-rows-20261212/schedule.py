"""Enumerate allowable affine spaces retained across the high adder."""
from coordinates import *
from signs import filter,search
from functools import lru_cache
def rank(L):return len(mat(L)[0])
def products(B,d):
 if d==2:return quad(B)
 return [x&y for x in B for y in quad(B)]
def lift(B,Q,d):
 M=mat(products(B,d))[0]
 return mat([rem(M,x) for x in Q])[1]
def mask(s):return sum(1<<i for i in s)
def get(S,x):return xorlist(S,vec(x))
def complete(B,Q):
 result=[]
 while True:
  for v in lift(B,Q,2):
   a=get(Q,v)
   if rank(B+[a])>rank(B):
    result.append(v);B=B+[a];break
  else:return result
# The selected M differs from M0 by 1+u and hence has the same free span.
M=(xs(5,11,12,20)&xs(6,10,11,33,8,9))^xs(5,6,10,11,12,33,8,9,24)
Q=[A[8],A[9],A[24],A[25],M,V,U]
def scan():
 # Store V+q25 to make Y0, U for adder 1. Free base of 11
 # affine coordinates includes constant. At most five extra directions.
 st={(0,40):(0,[40],[])}
 hits=[]
 for k in range(1,6):
  nxt={};valid=0
  for key,(cost,seq,steps) in st.items():
   if 64 in key:
    base=xo+[A[31]]+[get(Q,i)for i in seq]
    pre=complete(base,Q)
    if len(pre)+len(seq)==7:
     hits.append((cost,seq,steps,pre));valid+=1
   if k==5:continue
   b=ms+[Y0,Y1]+[get(Q,i)for i in seq[1:]]
   for d in (2,3):
    if cost+d-2>2:continue
    for v in span(lift(b,Q,d))[1:]:
     if v in key:continue
     new=tuple(sorted(span(seq+[v])));wt=cost+d-2
     if new not in nxt or wt<nxt[new][0]:nxt[new]=(wt,seq+[v],steps+[d])
  print('dimension, sampled spaces, feasible across high cut',k,len(st),valid)
  st=nxt
 print('candidates',len(hits))
 for cost,seq,steps,pre in sorted(hits):
  print('trial',seq,steps,pre)
  b=ms+[Y0,Y1];ok=True
  for i,d in zip(seq[1:],steps):
   v=get(Q,i)
   if d==3 and not filter(b,v,sys.argv[1]):ok=False;break
   b=b+[v]
  if ok:
   print('chosen',seq,steps,pre)
   return seq
if __name__=='__main__':
 assert scan()==[40,2,4,8,64]
 b=ms+[Y0,Y1]
 for base,t in [([A[k] for k in qa+[8,9,24,25]],V),(b+[A[9]],A[24]),(b,A[9]),(co,Y0)]:
  d=rank(quad(base));inc=rank(quad(base)+[t])-d
  print('quadratic rank, augmented',d,d+inc);assert inc==1
 print('width: input span, live rank incl constant',rank(xo+[A[31]]),rank(xo+[A[31],V,A[9],A[24],A[25],U]))
