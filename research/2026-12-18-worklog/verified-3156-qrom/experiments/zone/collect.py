"""Read the attached D1560.  Lines are 1-based, counting declarations."""
from rank import *
from functools import reduce
from operator import xor
N=3133452
M=(1<<N)-1
x=np.arange(1,N+1,dtype=np.uint32)
u=[18,34,35,20,33,11,5,19,3,32]
v=[21,16,26,12,10,2,6,4,0,22]
tr=[(i,o,a,g)for i,o,a,g in trace(d) if 48918<=i<50406]
ids=[i for i,o,a,g in tr if o=='CCX']
assert len(ids)==14
A=dict(sim(x,set(ids+[48444,48918,50406])))
Q=A[50406]
f=[Q[13]]
for a,b in zip(u,v):f.append(f[-1]&~(Q[a]|Q[b]))
assert f[-1]==0
SS=[a^b for a,b in zip([M]+f,f)]
assert sum(m.bit_count()for m in SS)==N
def enc(z):
 assert all((z&r) in (0,r) for r in SS)
 return sum(1<<i for i,t in enumerate(SS) if z&t)
print('classes',[s.bit_count()for s in SS])
assert Q[15]==(f[0]&Q[16])
assert all(A[48444][j]==A[48918][j]for j in v)
y=[0]*36
for j,l in enumerate(v):y[l]=1<<j
S=[];G=[];C=[]
for i,o,a,g in tr:
 if o in ('CX','SWAP','CCX','HMR','X','CSWAP'):assert g==I and o not in ('X','CSWAP')
 if o=='CX':y[a[1]]^=y[a[0]]
 if o=='HMR':y[a[0]]=0
 if o=='SWAP':y[a[0]],y[a[1]]=y[a[1]],y[a[0]]
 if o=='CCX':
  t=y[a[1]]
  S.append(t&1023);G.append(t>>10);y[a[2]]^=1<<(ids.index(i)+10)
  C.append(enc(A[i][a[0]]))
def trn(rows,n):return [sum((u>>j&1)<<i for i,u in enumerate(rows))for j in range(n)]
H0=[y[j]&1023 for j in v];assert H0==[1,2,4,8,16,64,32,128,256,512]
D=trn([y[j]>>10 for j in v],14)
old=trn(C,11);assert old[0]==0
assert S==[614,409,53,714,2,621,470,699,237,569,478,807,109,3]
print('S',S,'masks',C)
def proj(rows,t):return reduce(xor,[rows[j] for j in loc(t)],0)
def mulz(x):
 x<<=1
 return x^0x58d if x>=1024 else x
def sw(x):return proj(H0,x)
X=[0x2a6,1,2,4,8,16,64,32,128,256]
T=[]
def rk(a):return len(basis(a))
for s,m in enumerate(SS):
 rows=[z&m for z in [A[48918][j] for j in v]+[Q[j]for j in v+[15]]]
 b=basis(rows)
 piv=sorted(k.bit_length()-1 for _,k in b.values())
 assert all(j<10 for j in piv)
 assert direct(b,m)[0]
 raw=[direct(b,w)[1] for w in rows]
 ys=[sum(((z>>j)&1)<<k for k,z in enumerate(raw))for j in piv]
 assert len(ys)==(10 if not s else 11-s)
 assert rk([w&1023 for w in ys]+X[:len(ys)])==len(ys)
 for w in ys:
  z=sw(w&1023)
  for _ in range(s):z=mulz(z)
  assert z==((w>>10)&1023)
  assert (w>>20)==((z>>1)&int(s!=0))
 T.append(ys)
print('nested domain and multiplication by z^s mod 0x58d checked')
for keep in [False,True]:
 r=[]
 for i,j in [(0,1),(0,2),(1,2)]:
  rows=T[i]+T[j]
  r.append(rk([w if keep else w&0xfffff for w in rows])-rk([w&1023 for w in rows]))
 print('keep q15',keep,'rank differences',r,'lower bound',(sum(r)+1)//2)
 assert r==([10,9,9] if keep else [9,8,9])
base=[enc(A[48444][k]) for k in [13,17,28,29]]+[enc(f[0])]
def orth(B):return [j for j in range(1,1024)if all((j&(q>>1)).bit_count()%2==0 for q in B)]
assert set(orth(base))==set(span([30,45,75,390,645]))-{0}
assert orth(base+C)==[120,771,891]
print('control dual',orth(base+C))
with open('newtask.txt','w')as fp:
 def w(*args):print(*args,file=fp)
 w(*G);w(*D);w(*old[1:]);w(*(sum(((s&t).bit_count()%2)<<j for j,s in enumerate(S))for t in X))
 for h,t in enumerate(X):
  z=sw(t);out=[]
  for j in range(10-h):z=mulz(z);out.append(z^sw(t))
  w(*out)
assert Path('task.txt').read_bytes()==Path('newtask.txt').read_bytes()
print('task.txt byte-for-byte match')
