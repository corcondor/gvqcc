"""Rank check on the two late controlled corrections. Original builder Syed Asad Ali.
Usage: python seven.py PATH_TO_EARLY_DIRECTORY"""
import numpy as np,itertools,sys,kickmix,json,hashlib
from pathlib import Path
folder=Path(sys.argv[1])
sys.path.insert(0,str(folder/'base'))
import sym
file=folder/'early36.kmb'
sha=hashlib.sha256(file.read_bytes()).hexdigest()
assert sha=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
s=str(kickmix.Circuit.from_file(str(file))).splitlines()[23:]
st=sym.State()
def vals(q):
 assert all(not k for k in q)
 return np.unpackbits(np.frombuffer(q.get(frozenset(),0).to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N]
def packed(W):
 out=np.zeros(sym.N,'i4')
 for k,i in enumerate(W):out|=vals(st.q[i]).astype('i4')<<k
 return out
def rank(A):
 B={}
 for j in A:
  while j and j.bit_length() in B:j^=B[j.bit_length()]
  if j:B[j.bit_length()]=j
 return len(B)
st.apply(s[:19756]);S=packed([13,17,28,29]);assert sorted(set(S))==list(range(11))
st.apply(s[st.clock:19834]); W=[21,16,26,12]; B=[18,34,35,20]
a=packed(W+[6,22]);b=packed(B+[5,32])
st.apply(s[st.clock:19964]);y=packed(W+[6,22]);z=packed(B+[5,32])

import subprocess,tempfile
mats=[]
for i in range(11):
 m,n=[np.unique((u[S==i]<<6)|v[S==i]) for u,v in ((a,y),(b,z))]
 assert np.array_equal(m,n)
 M={int(t)>>6:int(t)&63 for t in m}
 assert len(M)==len(m) and M[0]==0
 assert all((x^y)&48==0 for x,y in M.items())
 assert all(M[x^y]==M[x]^M[y] for x in M for y in M)
 mats.append(M)
assert all(mats[0][x]==x for x in range(64))
R=[[rank([mats[i][x]^mats[j][x] for x in set(mats[i])&set(mats[j])])for i in range(j)]for j in range(11)]
def fwd(x,w):
 a,b,c,d,u,v=[x>>i&1 for i in range(6)]
 e=a^b^c^d
 l=[a^e,b^e,c^e,d^e,e]
 for i,(j,k) in enumerate([(1,0),(3,1),(4,0),(4,2),(3,4),(1,2)]):
  if w>>i&1:l[j],l[k]=l[k],l[j]
 a,b,c,d,e=l
 if w>>6:
  t=u^v^d^a
  a^=t;c^=t
 return (a^e)|((b^e)<<1)|((c^e)<<2)|((d^e)<<3)
def mask(v):return sum(((v>>(10-i)).bit_count()%2)<<i for i in range(11))
V=[(512,273,128,64,34,8,4),(512,273,128,64,40,4,2)]
opts=[[w for w in range(128)if all(fwd(x,w)==(y&15) for x,y in m.items())] for m in mats]
def gen(vals,dist):
 ks=[(i,j,dist(i,j))for i,j in itertools.combinations(range(len(vals)),2)]
 opts=[0]
 for h in vals[1:]:
  ns=[]
  for mask in opts:
   letters=[mask>>(7*i)&127 for i in range(h)]
   m=0
   for i in range(6):
    if all((l>>i^l>>(i+1))&1==0 for l in letters):m|=1<<i
   for b in range(128):
    if m&~b&(b>>1):continue
    if h==4 and letters[1]^letters[2]^letters[3]^b:continue
    if any((l^b).bit_count()<dist(i,h) for i,l in enumerate(letters)):continue
    ns.append(mask|(b<<(7*h)))
  opts=ns

 return [[x>>(7*i)&127 for i in vals]for x in opts]

idx=(1,2,5,6)
assert all(a^b^c^d for a,b,c,d in itertools.product(*(opts[i]for i in idx)))
P=[0,1,2,5,6,4,3,7]
def d(i,j):
 a,b=sorted([P[i],P[j]])
 return R[b][a]
words=gen(range(8),d)
rows=[]
with tempfile.TemporaryDirectory() as folder:
 exe=Path(folder)/'seven'
 subprocess.run(['g++','-O3','-std=c++17','-march=native',str(Path(__file__).with_suffix('.cpp')),'-o',str(exe)],check=True)
 for k,v in enumerate(V):
  basis=[mask(c) for c in v]+[2047]
  assert rank(basis)==8
  checks=[idx,(1,2,9,10),((4,5,8,9),(1,2,4,7))[k]]
  dual=[sum(1<<j for j in row) for row in checks]
  assert rank(dual)==3 and all((b&t).bit_count()%2==0 for b in basis for t in dual)
  W=[[x[P.index(i)]for i in range(8)]for x in words if not k or not x[1]^x[2]^x[5]^x[7]]
  inp=''.join(' '.join(str(m.get(i,-1))for i in range(64))+'\n' for m in mats)
  inp+=''.join(' '.join(map(str,w))+'\n' for w in W)
  out=subprocess.check_output([str(exe),str(k)],input=inp,text=True)
  assert 'FOUND' not in out
  nodes=list(map(int,out.split()))
  assert len(nodes)==8 and nodes[0]==len(W)
  rows.append(dict(V=v,parity=checks,controls_mod_permutation=len(W),nodes_by_depth=nodes,completions=0))
print(json.dumps(dict(parent=sha,inputs=sym.N,domains=[len(m)for m in mats],fixed_topology_words=opts,checks=rows),indent=2))
