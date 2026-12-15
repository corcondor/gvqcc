from itertools import combinations
from fractions import Fraction
from pathlib import Path
from functools import reduce
from operator import xor
import markerReplay as M
import json,numpy as np

M.K=['']+M.read('child599.kmb')
import inspect
R=inspect.getsource(M.replay).Replace('xx','xx') if False else inspect.getsource(M.replay)
R=R.replace("if g=='Z_POW':continue", "if g=='Z_POW':yield k,g,[int(w[1][1:])],h,q,b;continue")
exec(R,M.__dict__)
xs=list(np.unique(np.r_[np.arange(1,257),np.linspace(1,3133452,2048,dtype=int)]))
xs=list(map(int,xs));n=len(xs); F=(1<<n)-1
v=1<<2124
pulse={k:int(l.split()[1][1:])for k,l in enumerate(M.K)if l.startswith('Z_POW') and l.endswith(' if b2124') and (Fraction(l.split()[2])*4).denominator==1 and int(Fraction(l.split()[2])*4)&1}
birth=next(k for k,l in enumerate(M.K)if l.endswith('b2124')and l.startswith('HMR'))
assert len(pulse)==6
# Store span-changing cuts, including cuts before/after measurements and the final cut.
W={}; V={}; keep=False
def basis(q):
 B={}; L=[]
 for s,a in enumerate(q+[F]):
  g=a; c=0
  while g:
   d=g.bit_length()
   if d not in B:
    B[d]=(g,c^(1<<len(L)));L.append(s);break
   h,b=B[d];g^=h;c^=b
 return B,L
def solve(x,B):
 c=0
 while x:
  d=x.bit_length()
  if d not in B:return None
  h,b=B[d];x^=h;c^=b
 return c
for k,g,p,u,q,b in M.replay(xs,v,len(M.K)-1):
 if k in pulse:V[k]=q[pulse[k]]
 if k>birth and (keep or k in pulse or k==birth+1):
  W[k]=q[:];keep=False
 if u and g in ('HMR','CCX','CSWAP'):keep=True
print('sites',pulse,'birth',birth,'sample',n,'cuts',len(W),flush=True)
assert len(V)==6 and reduce(xor,V.values(),0)==0
ts={}
for ks in combinations(V,3):
 t=reduce(xor,(V[k]for k in ks),0);ts.setdefault(t,[]).append(ks)
out=[]
for k,q in W.items():
 B,J=basis(q)
 for t,ks in ts.items():
  z=solve(t,B)
  if z is None:continue
  out.append([k,ks,[j for i,j in enumerate(J)if z>>i&1]])
print('odd 3->1 unique parity targets',len(ts),'matching fits',len(out),out[:10],flush=True)
Path('mio599_b2124_triple_affine.json').write_text(json.dumps(out))



def add_scaled(P,f,a):
 a%=8;c=0
 for i in range(3):
  g=f if a>>i&1 else 0;old=P[i];P[i]=old^g^c;c=(g&old)^(c&(g^old))
def tracked():
 B={};L=[]
 seen=set()
 for k,q in W.items():
  for i,a in enumerate(q+[F]):
   if a in seen or not a:continue
   seen.add(a);g=a;c=0
   while g:
    d=g.bit_length()
    if d not in B:
     B[d]=(g,c^(1<<len(L)));L.append((k,i));break
    h,b=B[d];g^=h;c^=b
 return B,L
B,L=tracked()
for k,ks,form in out:
 if k!=16058:continue
 for tri in ks:
  for sgn in (1,-1):
   Y=[0,0,0]
   for l in tri:add_scaled(Y,V[l],int(Fraction(M.K[l].split()[2])*4))
   t=reduce(xor,(V[l]for l in tri),0)
   add_scaled(Y,t,-sgn);assert Y[0]==0
   f=solve(Y[1],B); z=[h for j,h in enumerate(L)if f>>j&1] if f is not None else None
   print('S timing rank',len(B),'tri',tri,'T',sgn,'even residual',Y[1].bit_count(),'S expression',z,flush=True)
tri=(15534,15722,16058); Z=[0,0,0]
for l in tri:add_scaled(Z,V[l],int(Fraction(M.K[l].split()[2])*4))
add_scaled(Z,reduce(xor,(V[l]for l in tri),0),-1)
sops=[(15533,3),(15533,4),(15718,30),(16060,4)]
U={}
for signs in map(lambda i:tuple(1 if i>>j&1 else -1 for j in range(4)),range(16)):
 P1=Z[:]
 for (k,i),sgn in zip(sops,signs):add_scaled(P1,W[k][i],-2*sgn)
 assert P1[:2]==[0,0]
 U[signs]=P1[2];print('equal S alone',signs, P1[2].bit_count(),flush=True)
for stop in (16060,16371,18000,len(M.K)-1):
 B2={};J2=[];seen=set()
 for k,q in W.items():
  if k>stop:break
  for (i,w),(j,z) in combinations(enumerate(q+[F]),2):
   if not (w&z) or (w&z) in seen:continue
   f=w&z;seen.add(f);g=f;c=0
   while g:
    d=g.bit_length()
    if d not in B2:B2[d]=(g,c^(1<<len(J2)));J2.append((k,i,j));break
    a,b=B2[d];g^=a;c^=b
  if len(B2)==n:break
 C=[]
 for signs,f in U.items():
  s=solve(f,B2)
  if s is not None:C.append((s.bit_count(),signs,[a for i,a in enumerate(J2)if s>>i&1]))
 print('timed Z/CZ rank',stop,len(B2),'fits',len(C),'best',sorted(C)[:1],flush=True)
 if C:
  Path('mio599_b2124_probe_patch.json').write_text(json.dumps(dict(delete=tri,T=[16058,3,1],S=[[k,i,s]for (k,i),s in zip(sops,sorted(C)[0][1])],CZ=sorted(C)[0][2])))
  break
