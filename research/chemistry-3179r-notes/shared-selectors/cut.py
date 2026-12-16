from geometry import *
import time
banks=(0,1,5,7,11)
def cov(B,x):
 for h in sorted(B,reverse=True):
  if x>>h&1:x^=B[h][0]
 return x
def span(x):
 return [e[0]for e in bs(x).values()]
def annihilate(k):
 V=build(k)[1];M,V,Y,G,K,*_=build(k)
 T=orth(K,190)
 groups=list(G.values());Av=list(G)
 n=sum(len(A)for A in groups)
 assert rank(T)==143 and len(K)==47
 B=bs(K);assert not any(not red(B,1<<u)[0]for u in range(190))
 print(k,'total',n,'plane dims',Counter(map(len,groups)))
 # if λ∈K cuts a plane's output space, projection of T must be spanned even replacing individual pair columns by arbitrary linear combinations that respect the missing form
 B0=bs(T)
 blacklist=[];forced=[];Eqs={};tests=0
 keep=[]
 for i,E in enumerate(groups):
  V0=[j for ix,A in enumerate(groups) if i!=ix for p in A for j in p]
  Q=orth(V0,190)
  a=len(Q)
  if not a:continue
  C=mat(Q,190)
  P=[comb0 for comb0 in (apply(C,t)for t in T)]
  Z=bs(P)
  U=[apply(C,j)for p in E for j in p]
  H=orth(mat(U,a),len(U))
  S=span([z for h in H for z in (ev(h),ev(h>>1))])
  white=[]
  for x in vals(orth(S,len(E))):
   if not x:continue
   tests+=1
   G0=bs([j for m in orth([x],len(E))for j in [apply(U[::2],m),apply(U[1::2],m)]])
   if all(not red(G0,p)[0]for p in Zkeys(Z)):white.append(x)
   else:blacklist.append((i,x))
  # more generally, each functional along a low line must vanish on directions forced into W' by other groups
  for p in (0,1,2):
   V1=V0+[h[p] if p<2 else h[0]^h[1]for h in E]
   L=orth(V1,190)
   A=mat(L,190)
   if not L:continue
   Y=[pair[1-p] if p<2 else pair[0] for pair in E]
   # if Y independent modulo other columns, T forces these combinations and companion directions
   D=[apply(A,q)for q in Y]
   if len(D)==rank(D):
    X=bs(D)
    for w in span([apply(A,t)for t in T]):
     ix=red(X,w)[1]
     forced.extend([apply(list(j),ix)for j in zip(*E)])
  keep.append((i,len(E),a,len(Z),len(white)))
 print(k,'projection losses',(Counter(t[1:]for t in keep)),'forced',rank(T+forced)-len(T),'blacklist',len(blacklist),'/',tests)
 return K,T,groups,forced
def ev(h):
 return sum(1<<(i//2)for i in ids(h)if i%2==0)
def Zkeys(Z):
 return [r[0]for r in Z.values()]
def depth(K,T,groups):
 full=sum(groups,[])
 U=[a for p in full for a in p];num=len(U)
 ker=null(U)
 D=mat(ker,num)
 X=bs(U);pri=[red(X,t)[1]for t in T]
 Q=mat(pri,num)
 # singleton-dropping forced closure. If a set of pairs is known unusable, its coordinates K_J must project onto all of T_J
 print('pair basis count',num//2,len(ker)//2,'droppable1',sum(rank([D[2*i],D[2*i+1]])==2 for i in range(num//2)))
 for m in (1,2,3,4,5):
  xx=[x for a in groups if len(a)>m for p in a for x in p]
  J=orth(xx,190);A=mat(J,190);H=mat(K,190)
  f=[t for a in groups if len(a)<=m for t in a if any(apply(A,x)for x in t)]
  coeff=[apply(H,x)for p in f for x in p]
  print(m,'quot',len(J),rank([apply(A,t)for t in T]),'live pairs',len(f),'rk',rank([x for t in f for x in t]),rank(coeff))
if __name__=='__main__':
 for k in banks:
  K,T,groups,forced=annihilate(k)
  depth(K,T,groups)
