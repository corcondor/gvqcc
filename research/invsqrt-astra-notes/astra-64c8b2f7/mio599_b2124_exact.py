from chi63_replay import *
import inspect
from fractions import Fraction
L=read('child599.kmb')
T=[15534,15722,16058]; W=[15533,15718,16060]; Qs={}; S={}
def hook(k,g,w,Q,B,u,st):
 if k in set(T+W):Qs[k]=Q[:];S[k]=not st
V=globals().copy();V['hook']=hook
src=inspect.getsource(replace).replace("if g=='PUSH_CONDITION':","hook(k,g,words,Q,B,use,stack)\n        if g=='PUSH_CONDITION':")
exec(src,V);V['replace'](L[:16060],[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)],[{}for _ in range(6112)],30000)
F=[Qs[k][int(L[k-1].split()[1][1:])] for k in T]
S0=[(15533,3),(15533,4),(15718,30),(16060,4)]
G=add(one,Qs[16058][3])
sigs=[Qs[k][i]for k,i in S0]
def add_scaled(P,f,a):
 a%=8;c={}
 for i in range(3):
  t=f if a>>i&1 else {}
  o=P[i];P[i]=add(add(o,t),c);c=add(mul(o,t),mul(c,add(o,t)))
P=[{},{},{}]
for k,f in zip(T,F):add_scaled(P,f,int(Fraction(L[k-1].split()[2])*4))
add_scaled(P,G,-1)
print('unconditional scope',S)
print('odd target support',[(z.bit_count(),b.bit_count())for z,b in P[0].items()])
for f in sigs:add_scaled(P,f,-2)
print('even residue modulo 4',[(z.bit_count(),b.bit_count())for z,b in P[1].items()])
print('raw mod8 sign pool',[(z.bit_count(),b.bit_count())for z,b in P[2].items()])

