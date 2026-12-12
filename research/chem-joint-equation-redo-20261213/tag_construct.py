exec(open('tag_gauge.py').read().split('allC=[]')[0])
import random
def rec(word):
 u=np.zeros((n,76));u[:,0]=1.
 for j,(a,b) in enumerate(edges):
  t=word[:,j]*np.pi/64;x=u[:,a].copy();y=u[:,b].copy()
  u[:,a]=np.cos(t)*x-np.sin(t)*y;u[:,b]=np.sin(t)*x+np.cos(t)*y
 return u
U=rec(w); new=w.copy();changed=[];max_exact=0.;all32=0
# Each address independently: impose zero tags and sign equality on
# all final nonzero components. Integer angle modifications are exact.
def equations(a):
 sign=[None]*76;sign[0]=0;rows=[]
 for j,(p,c) in enumerate(edges):
  v=int(w[a,j])%128;k=1<<(2*j);s=1<<(2*j+1);t=int(oldtags[a,j%5]);d=v^((-v)%128)
  if sign[p] is None:
   rows.append((k,t,j%5));continue
  row=k^(s if ((d>>5)^(d>>6))&1 else 0)
  rows.append((row,t,j%5))
  P=sign[p]^k;C=P^s
  sign[p]=P if v%64!=32 else None
  sign[c]=C if v%64!=0 else None
 active=[v for v in sign if v is not None]
 rows.extend((v^active[0],0,-1) for v in active[1:])
 return rows
for a in range(n):
 rows=equations(a)
 # 32 choices of common tag, exact elimination
 for mask in [0]:
  B=echelon([(r,b^((mask>>j)&1) if j>=0 else b) for r,b,j in rows]);assert B is not None,(a,mask)
  all32+=1
  if mask==0:
   # Use deterministic free vars=0 initially; optimize changes by exact
   # nullspace flips, each maintaining all constraints.
   v=solution(B)
   piv=set(B);ker=[]
   for f in range(150):
    if f in piv:continue
    d=1<<f
    for j,(row,b) in sorted(B.items()):
     if (row&d).bit_count()%2:d^=1<<j
    ker.appen¶»§q«^