from joint import *
@cache
def possibles(S,t):
 F=facs(S,t,4);Z=[lin(S,v) for v in F]
 Q=mat(S,3);r=rem(Q,t)
 pairs=list(combinations(range(len(F)),2))
 bs=[Z[i]&Z[j] for i,j in pairs]
 M=[[rem(Q,a&b)for a in bs] for b in bs]
 table=sorted(span(F)[1:]);idx={v:i for i,v in enumerate(span(F))}
 out={}
 for i,a in enumerate(table):
  for b in table[i+1:]:
   if a^b<b:continue
   x=idx[a];y=idx[b]
   c=[t for t,(j,k) in enumerate(pairs) if (x>>j&y>>k^x>>k&y>>j)&1]
   if solve(basis([combine(s,c) for s in M])[0],r)==None:continue
   D=lin(S,a)&lin(S,b);out.setdefault(rem(basis(S)[0],D),(a,b,D))
 return list(out.values())
def simultaneous(U,t,V,w):
 # D is created over U and available at V which contains U.
 R=mat(tuple(V),4);Q=mat(tuple(V),3)
 y=rem(Q,w)
 S=tuple(U);F=possibles(S,t)
 n=len(F);F=[a for a in F if all(not rem(R,lin(S,b)&w)for b in a[:2])]
 B=len(F);F=[a for a in F if ready(V,w,3,a[-1])]
 return n,B,F
if __name__=='__main__':
 for k,C,T,S in iterate():
  if [a for a,b in C]!=[1,2,2]:continue
  n,m,F=simultaneous(S[1],T[1],S[2],T[2])
  print(k.i,len(facs(S[1],T[1],4)),n,m,len(F),[(a,b) for a,b,D in F[:3]],flush=True)
