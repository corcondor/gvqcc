"""Necessary 2-product overlap test for a quartic measured before a cubic."""
from overlap import *
for k,C,T,S in iterate():
 if k.i not in (27,31,32):continue
 U,V=S[1:3];f=T[2];g=T[1]
 M=mat(tuple(V),4);K=trim([lin(V,a) for a in facs(V,f,4)])
 J=basis([rem(M,x&f)for x in U])[1]
 W=[lin(U,j)for j in J if j!=1]
 assert len(K)==len(facs(V,f,4))
 B=mat(tuple(V),3);z=rem(B,f)
 # f4 = D * l * m with D=a*b, a,b,l in W, m in K.
 R=basis([rem(B,a&b&l&m)for a,b,l in combinations(W,3)for m in K])[0]
 print(k.i,'W,K',len(W),len(K),'rank',len(R),'augmented',len(R)+int(bool(rem(R,z))),flush=True)
 if rem(R,z):continue
 print('cubic kernel',len(facs(U,g,3)),flush=True)
 C=first(tuple(U),g)
 D=[(a,b,d)for a,b,d in C if ready(V,f,3,d)]
 print('individual cubic donors',len(C),'also lowering quartic',len(D),flush=True)
