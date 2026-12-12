"""Lower bounds on the specific low relaxed reverse routes. Original builder Syed Asad Ali."""
from xor_cut import *
from phase import kernel
from place import closure

def first():
 z=Joint(paths[2])
 S=Y0+[B[1]^B[3],B[4]^B[6]];U=S+[B[8]];V=U+[B[4]]
 r=z.L[769];W=V+[r]
 f=B[10];g=B[4]
 for i in [2,4,8,12,18,21,26]:
  q=Joint(paths[i])
  assert q.L[769]==r
  T=Y0.copy()
  for h,d,H in [(32,3,S),(4,4,U),(769,3,V),(128,4,W)]:
   T=closure(T,forward(paths[i]))
   assert len(T)==len(H)==len(trim(T+H))
   assert rem(mat(tuple(T),d-1),q.L[h]) and not rem(mat(tuple(T),d),q.L[h])
   T.append(q.L[h])
 print('shared route 2,4,8,12,18,21,26. degrees 3,4,3,4, dimensions 13,14,15,16')
 M=basis(trim(prod(W,3))+trim(prod(U,4)))[0]
 print('D3(W)+D4(U)',len(M),'augmented',len(M)+int(bool(rem(M,f))))
 assert rem(M,f)
 H=kernel(W,f,4)
 assert len(H)==4
 q=rem(mat(tuple(W),3),f)
 raw=eligible=special=0
 E=trim(quad(U))
 for a,b in combinations(sorted(span(H)[1:]),2):
  if a^b<b:continue
  raw+=1
  x=lin(W,a)&lin(W,b)
  G=basis([rem(mat(tuple(W),3),d&x) for d in E])[0]
  if solve(G,q)==None:continue
  eligible+=1
  if min(a,b,a^b)<(1<<len(U)):special+=1
 print('planes K4(W)',raw,'single D quadratic in U',eligible,'with factor in U',special)
 assert (raw,eligible,special)==(35,16,0)
 H=kernel(V,r,3)
 assert len(H)==7
 C=basis(quad(V)+trim(prod(U,3)))[0]
 assert rem(C,r)
 print('D2(V)+D3(U)',len(C),'augmented',len(C)+1)
 cnt=Counter()
 for i,j in combinations(sorted(span(H)[1:]),2):
  if i^j<j:continue
  cnt['all']+=1
  d=lin(V,i)&lin(V,j)
  if rem(mat(tuple(V+[d]),2),r):continue
  cnt['r']+=1
  for b in [0,B[4]]:
   x=d^b
   if rem(mat(tuple(U),2),x):continue
   cnt['rquad']+=1
   if rem(mat(tuple(U+[x]),3),B[4]):continue
   cnt['r4']+=1
   for c in [0,B[8]]:
    y=x^c
    if rem(mat(tuple(S),2),y):continue
    cnt['r4quad']+=1
    if rem(mat(tuple(S+[y]),2),B[8]):continue
    cnt['r48']+=1
 print('K3(V)',dict(cnt),'all three fees shared',cnt['r48'])
 assert cnt['all']==2667 and not cnt['r48']
 D=Y0[7]&(Y0[8]^Y0[10])
 assert not rem(mat(tuple(S),2),D)
 assert not rem(mat(tuple(S+[D]),2),B[8])
 assert not rem(mat(tuple(U+[D]),2),g^(Y0[5]&Y0[6]&(Y0[8]^B[8]^D)))
 print('B4 and B8 sharing exists. 1.25 paid for these two.')

def sibling(i,seq):
 z=Joint(paths[i]);T=Y0.copy();vals=[0,1,2,3,4]
 for h,d in seq:
  T=closure(T,forward(paths[i]))
  t=z.L[h]
  assert rem(mat(tuple(T),d-1),t) and not rem(mat(tuple(T),d),t)
  vals=[(x+vals[max(j,d-2)])/2 for j,x in enumerate(vals)]
  print(i,'add',h,'dim',len(T),'degree',d,'lower',vals)
  T.append(t)
 assert len(closure(T,forward(paths[i])))==22
 return vals
if __name__=='__main__':
 first()
 assert sibling(29,[(32,3),(1216,5),(196,3),(1,4)])[0]==2.1875
