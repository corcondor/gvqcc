"""Rule out any three-paid sign for f=B1 on a specified cut. Original builder Syed Asad Ali."""
from core import *
def powers(S,n):
 A=[one]
 for _ in range(n):
  A=trim([a&b for a in A for b in S])
 return A
def terms(S,k):
 return [reduce(int.__and__,c,one)for c in combinations(S,k)]
def excl(S,f):
 T2=powers(S,2);M2=basis(T2)[0];T3=powers(S,3);T4=powers(S,4)
 M4=basis(T4)[0];M5=basis(powers(S,5))[0]
 r4=rem(M4,f)
 assert r4 and not rem(M5,f)
 K=basis([rem(M5,f&s)for s in S])[1];assert K[0]==1
 R=[lin(S,k)for k in K[1:]]
 P=span(R);n=len(R)
 print('input dimension',len(S),'D4,D5 ranks',len(M4),len(M5),'K5 basis masks',K,flush=True)
 # v mod D4 must be A*B*X*Y*Z, all five factors in K5.
 # In particular every A in the first plane gives v in D4 + A*D4(K5).
 G=terms(R,4);F=[[rem(M4,r&g)for r in R]for g in G]
 good={k for k in range(1,len(P))if solve(basis([lin(row,k)for row in F])[0],r4)is not None}
 print('initial planes',(len(P)-1)*(len(P)-2)//6,'eligible factors',len(good),flush=True)
 # Compute D4(S+D)/D4(S) from D*(D3(S)/D2(S)), using a precomputed linear map.
 pairs=list(combinations(range(n),2));pcol=[R[x]&R[y]for x,y in pairs]
 G3=trim(T2+T3)[len(T2):]
 MM=[[rem(M4,z&p)for p in pcol]for z in G3+[f]]
 offs=[rem(M4,z&f)for z in S]
 cnt=Counter()
 for h,i in combinations(sorted(good),2):
  if i>h^i or h^i not in good:continue
  cnt['factor filter']+=1
  D=P[h]&P[i];U=S+[D]
  c=[j for j,(x,y)in enumerate(pairs)if ((h>>x&i>>y)^(h>>y&i>>x))&1]
  *m4,v4=[combine(row,c)for row in MM]
  N=basis(m4)[0]
  if solve(N,r4)is None:continue
  cnt['D4(U)']+=1
  H=basis([rem(N,x)for x in offs+[v4]])[1]
  assert H[0]==1
  # At least one quartic factor must use D, since f is not in D4(S).
  if H[-1]<(1<<len(S)):continue
  cnt['K4 uses D']+=1
  Y=[lin(U,x)for x in H[1:]]
  M=basis(T3+[D&t for t in T2])[0]
  quart=terms(Y,4)
  if solve(basis([rem(M,q)for q in quart])[0],rem(M,f))is None:continue
  cnt['D3(U)+K4^4']+=1
  # Final direct check in the ambient truth tables.
  Q=quad(U)+[a&b&s for a,b in combinations(Y,2)for s in U]+quart
  if solve(basis(Q)[0],f)is not None:cnt['survivors']+=1
 print('filters',dict(cnt),'survivors',cnt['survivors'],flush=True)
 return cnt
if __name__=='__main__':
 D=(B[9]^B[10]^B[16])&(B[8]^B[10]^B[17])
 S=[L[k]for k in E]+[B[1]^B[3],B[4]^B[6],B[8],D^B[8]]
 n=excl(S,B[1])
 assert n['survivors']==0
