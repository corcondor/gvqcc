"""Check q9 selector configurations. Original builder Syed Asad Ali.
IO: python make.py PATH_TO_BASE PATH_TO_EARLY36
"""
import sys,hashlib,struct,subprocess,itertools,json,numpy as np
from pathlib import Path
sys.path.insert(0,sys.argv[1]);import sym,kickmix
source=Path(sys.argv[2]);sha=hashlib.sha256(source.read_bytes()).hexdigest()
assert sha=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
s=str(kickmix.Circuit.from_file(str(source))).splitlines()[23:]
def span(v):
 T=[0]
 for w in v:T+=[x^w for x in T]
 return T
C=[35,16,34,21,18,1,27,7]
P=[3462195041701725120,918734389213597440,1153229952049488450,675698299707101190,6147787814080866976,5809731893907710112,15673160033758113798]
def label(w):
 x=(w^w>>7)&127
 if x&4:x^=5
 return x&3|((x>>3)<<2)
st=sym.State();st.apply(s[:10829])
assert not any(st.q[j] for j in (9,14,15,30))
before=st.q.copy()
st.apply(s[10829:11077])
assert all(st.q[j]==before[j] for j in range(36) if j!=9)
for i,row in enumerate(s[11077:],11077):
 if any(f'b{k}' in row.split() for k in range(2711,2715)):
  assert row.startswith('PUSH_CONDITION') and all(r.startswith('CZ ') for r in s[i+1:s.index('POP_CONDITION',i)])
def pack(q):
 assert not any(q)
 return np.unpackbits(np.frombuffer(q.get(frozenset(),0).to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N]
qs=[pack(q) for q in st.q]
labels=sum(qs[w]<<j for j,w in enumerate(C))
W=sorted(map(int,np.unique(labels)))
assert len(W)==191
zi=qs[9]
assert len(np.unique(labels.astype('u2')+256*zi.astype('u2')))==191
rng=np.random.default_rng(321)
n=24576
ids=rng.choice(sym.N,n,replace=False)
assert set(labels[ids])==set(W)
def mask(a):return int.from_bytes(np.packbits(a[ids],bitorder='little'),'little')
orig=[mask(a) for a in qs]
oldall=sym.ALL;sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
X=sym.State();X.q=[sym.scalar(q)for q in orig]
assert all(v==oldall for p in st.bits.values() for v in p.values())
X.bits={key:{m:sym.ALL for m in p} for key,p in st.bits.items()}
Wsmall={w:mask(labels==w)for w in W}
def lift(v):return sum(Wsmall[w] for w in W if v>>label(w)&1)
def dirs():return {sym.ALL}|{x for y in X.q for x in y.values()}
A={x&y for x,y in itertools.combinations_with_replacement(dirs(),2)}
g=[lift(v)for v in P]+[orig[9]^(orig[7]&(orig[35]^orig[7])),orig[9]]
w_ext=[j for j in range(36)if j not in C+[9] and orig[j]]
extra=[orig[j]&v for j in w_ext for v in g]
count=0
for i,row in enumerate(s):
 if i<11077:continue
 try:X.apply([row])
 except ValueError as e:
  if str(e)!='unclosed condition':raise
 if row.split()[0] in ('CCX','CSWAP'):
  count+=1
  w=[int(x[1:])for x in row.split()if x.startswith('q')]
  for j in w[-(2 if row.startswith('CSWAP') else 1):]:
   A.update(t&v for t in X.q[j].values()for v in dirs())
assert X.stack==[sym.ONE]
print(len(A),count,len(extra),file=sys.stderr,flush=True)
wire=struct.pack('<iii',n,len(A),len(extra)+len(W))+b''.join(x.to_bytes(n//8,'little')for x in sorted(A)+extra+list(Wsmall.values()))
d=subprocess.check_output(['./project'],input=wire)
rank=int.from_bytes(d[:4],'little');d=d[4:]
m=n//8
assert len(d)==m*(len(extra)+len(W))
cols=[int.from_bytes(d[i:i+m],'little')for i in range(0,len(d),m)]
base={}
def reduce(v):
 for k in sorted(base,reverse=True):
  if v>>(k-1)&1:v^=base[k]
 return v
for x in cols[:len(extra)]:
 x=reduce(x)
 if x:base[x.bit_length()]=x
e=len(base);reduced=[reduce(v) for v in cols[len(extra):]]
def small(v):
 return sum((v>>i&1)<<j for j,i in enumerate(W))
z=sum(int(zi[ids][np.where(labels[ids]==w)[0][0]])<<i for i,w in enumerate(W))
basis={};p=[]
for v in reduced:
 y=0
 while v and v.bit_length() in basis:
  f,t=basis[v.bit_length()];v^=f;y^=t
 if v:
  basis[v.bit_length()]=(v,1<<len(basis));y^=1<<(len(basis)-1)
 p.append(y)
print(json.dumps(dict(parent=sha,sample=n,cut=11077,nonlinear_steps=count,columns=len(A),rank=rank,external=w_ext,extra_rank=e,local_dim=len(W)-len(basis),words=W,output=z,P=P,quotient=p),indent=1))
