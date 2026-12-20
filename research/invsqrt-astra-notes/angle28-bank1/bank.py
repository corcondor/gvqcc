# python bank.py <restored basis dir>. Produces an oversized research circuit.
import sys,os
from pathlib import Path
D=Path(__file__).resolve().parent
os.chdir(sys.argv[1]);sys.path.insert(0,os.getcwd())
from core import *
d=bytes.fromhex((D/'bank.hex').read_text());m=d[0];u=int.from_bytes(d[1:],'little')
def get(n):
 global u
 t=u&((1<<n)-1);u>>=n;return t
P=[(get(7),get(7),get(30))for i in range(94)]
S=[(get(j),get(j))for j in range(14,m)]
O=[get(7)for _ in P]
B=span([sum(s<<(30*j)for j in ix(v))for a,b,s in P for v in (a,b)])
assert len(B)==188
A=md.getwords(0)
X=[None,0,1,2,3,6,7,9,10,17,24,31,38,45]
Y=[j for j in range(1219)if not j&304]
R=trans([md.F]+[md.addr[j]for j in X[1:9]]+[A[j]^A[j-1]for j in range(6,35,7)],1219)
G=trans([R[j]for j in Y],14)
for a,b in S:G.append(val(a,G)&val(b,G))
L=trans([x^y for j,(x,y)in enumerate(zip(A,md.getwords(1)))if j%7<6],1219)
U=[sum((L[i]^L[i+j])<<(30*h)for h,j in enumerate((16,32,48,256,272,288,304))if i+j<1219)for i in Y]
Z=[express(B,v^U[0])for v in U[:128]]
r=random.Random(134);q=(1<<90)-1
F=[sum(s<<(30*j)for j in ix(v))&q for a,b,s in P for v in(a,b)]
K=ker(F)
for y in range(128,142):Z.append(express(span(F),(U[y]^U[0])&q)^val(r.getrandbits(len(K)),K))
V=[(x&q)|(c<<90)for x,c in zip(U,trans(G[:20],179))]
K=ker(V[:142])
for j in range(142,179):
 p=express(span([x if j<176 else x>>90<<90 for x in V[:142]]),V[j])
 Z.append(val(p^val(get(32),K),Z))
T=trans(Z,188)
H=trans([L[y]^reduce(xor,[s for i,(a,b,s)in enumerate(P)if z>>(2*i)&3==3],0)for y,z in zip(Y,Z)],30)
assert len(span(G+T+H))==142
U0=U[0];HOLD=14
code=Path('emit.py').read_text().split('def test(')[0]
exec(code.replace('160','179').replace('Op(179','Op(160').replace('92','m').replace('<=123','<m+32').replace('124+j','32+n+j').replace('(4,126)','(4,n+34)').replace('(4,6),(5,6)','(4,8),(5,8)').replace('12877','789'))
Q=[T[2*i+j]for i in O for j in (1,0)]
plans,fresh,last=alloc(G,Q,[],14)
low=trans([0]+[U0>>(30*j)&((1<<30)-1)for j in range(7)],30)
for a,b,s in P:
 for j in ix(s):low[j]^=(a&b)<<1
p=Roll(m);p.W[:14]=X;p.L=[None,4,5,8]+list(range(m+32,m+36))
p.emit(G,S,low,[],[express(span(G+fresh),h)for h in H],[P[i]for i in O],[],plans,Q,last)
t=md.load(1);t.ops=p.O
t.header=t.header[:1]+(m+36,)+t.header[2:]
f=D/'angle_k_1.kmb';f.write_bytes(t.to_bytes());t=NativeKMB.read(f)
for j in (0,1):
 z,_,e,_,_=md.simulate(1,md.getwords(j)+[0]*(m-92),t=t)
 assert z==md.addr+md.getwords(1-j)+[0]*(m-10) and not any(e)
print(t.stats())
