"""Regenerate the D1560 QROM derivative. Usage: python from_D1560.py D1560.kmb child.kmb"""
from copy import deepcopy
from pathlib import Path
import hashlib, sys
from collections import defaultdict
import numpy as np
import kickmix as km
if not __debug__:raise RuntimeError("Run without -O.")
parent = Path(sys.argv[1])
assert (
    hashlib.sha256(parent.read_bytes()).hexdigest()
    == "5b16f31a32f9e3d1272e9c76d3a7c321c5cc90ca4b5549471baf299c9d480efa"
)
d = [""] + str(km.Circuit.from_file(str(parent))).splitlines()


out=Path(sys.argv[2])
if out.exists():raise FileExistsError(out)
def sim(x,stops):
    """Bit-parallel all-zero measurement path, stopped before each selected line."""
    q=[int.from_bytes(np.packbits(((x>>i)&1).astype('u1'),bitorder='little').tobytes(),'little') for i in range(22)]+[0]*14
    M=(1<<len(x))-1
    for i in range(1,max(stops)+1):
        if i in stops:yield i,q.copy()
        op,*args=d[i].split()
        if op not in ('X','CX','CCX','CSWAP','SWAP','HMR') or 'if' in args:continue
        p=[int(v[1:]) for v in args]
        if op=='X':q[p[0]]^=M
        elif op=='CX':q[p[1]]^=q[p[0]]
        elif op=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
        elif op=='HMR':q[p[0]]=0
        else:
            j,k=p[-2:]
            v=q[j]^q[k]
            if op=='CSWAP':v&=q[p[0]]
            q[j]^=v;q[k]^=v
def loc(m):
    return [i for i in range(m.bit_length()) if m >> i & 1]


def rnd(n=4096, s=0):
    return np.random.default_rng(s).integers(1, 3133453, n, dtype=np.uint32)
class Span:
 def __init__(self):
  self.val={};self.keys=[]
 def reduce(self,v,c=0):
  while v:
   z = self.val.get(v.bit_length())
   if z is None:break
   v^=z[0];c^=z[1]
  return v,c
 def add(self,v,k):
  v,c=self.reduce(v)
  if v:
   self.val[v.bit_length()]=(v,c^(1<<len(self.keys)))
   self.keys.append(k)
 def solve(self,v):
  w,c=self.reduce(v)
  return None if w else [self.keys[j] for j in loc(c)]
x=np.unique(np.r_[np.arange(1,1025,dtype=np.uint32),rnd(4096),np.array([j*(4**k) for k in range(9) for j in range(1,48) if j*(4**k)<3133453],dtype=np.uint32)])
st=dict(sim(x,{*range(16991,17123),17125,17146,17162,17177,17203}))
q=st[16991];M=(1<<len(x))-1
s,t=q[28],q[14];a,b,c,dd,e,f,g=[q[j] for j in [31,3,11,33,26,7,18]];g^=M;r=q[13]&q[17]&q[1];v=q[13]&q[1]&(q[28]^q[14])
fx=[M^st[i][15] for i in [17049,17112,17083]]+[st[17122][15]]
old=[st[i][18] for i in [17020,17054,17121]]
base=q.copy();base[18]=0;base+=[M]
sf=Span()
for j,z in enumerate(base):
 for k,w in enumerate(base):sf.add(z&w,(0,j,k))
def extend(sf,i,pair):
 for j,u in enumerate(pair):
  for k,w in enumerate(base+list(pair)):sf.add(u&w,(i,j,k))
st.update(dict(sim(x,set(range(17122,17204)))))
fx=fx[:3]+[M^st[i][j]for i,j in [(17154,18),(17134,15),(17188,15),(17168,18)]]
old=old+[st[i][j]for i,j in [(17159,18),(17194,18),(17200,15)]]
def walk(path,li,seed,vals):
 hmr=[];ws=[(seed,0)];o=[0]*7
 for i,(j,erase,ctl,use,h) in enumerate(path):
  aa,bb=ws[-1];dirs=(aa,bb,aa^bb)
  k=dirs[j];z=dirs[(j+1)%3]
  if erase:hmr.append((i+1,z));z=0
  z^={10:s,12:t,6:s^t}[ctl] &((k if use else 0)^vals[i])
  ws.append((k,z))
  if h&7:o[(h&7)-1]=z
  if h>>3:o[(h>>3)-1]=z^k
 dirs=(k,z,k^z)
 hmr.extend([(11,dirs[(li+1)%3]),(12,dirs[li])])
 return hmr,ws,o
def solve(path,li):
 v=Span();N=len(x)
 def flat(lst):return sum((z if j<5 else z&~7)<<(j*N) for j,z in enumerate(lst))
 for i in range(7):
  for j,z in enumerate(base):v.add((z if i<5 else z&~7)<<(i*N),('o',i,j))
 for i in range(10):
  for j,z in enumerate(base):
   rr=[0]*10;rr[i]=z
   v.add(flat(walk(path,li,0,rr)[2]),('v',i,j))
 w=v.solve(flat([z^u for z,u in zip(fx,walk(path,li,g,[0]*10)[2])]))
 if w is None:return None
 vals=[0]*10;oo=fx.copy()
 for h,i,j in w:(oo if h=='o'else vals)[i]^=base[j]
 assert flat(walk(path,li,g,vals)[2])==flat(oo)
 return w,vals
def parse():
 z=open(Path(__file__).with_name('search.log')).read().splitlines()
 for i in range(0,len(z)-9,10):
  path=[]
  for u in z[i:i+10]:
   if u.startswith("hits"):return
   y=list(map(int,u.split()))
   if len(y)!=6:return
   j,d,c,w,o,p=y
   path.append((j,d,c if c==6 else c+8,w,o+8*p))
  yield i//10,0,path
def prior():
 u={}
 for i in range(16991,17201):
  if not d[i].startswith(('CZ ','Z ')):continue
  op,*p=d[i].split();assert p[-2]=='if'
  v=M
  for h in p[:-2]:v &= st[i][int(h[1:])]
  u[p[-1]]=u.get(p[-1],0)^v
 return u
def initsp(path):
 w,vals=solve(path,0);hmr,ws,o=walk(path,0,g,vals);sp=deepcopy(sf)
 for i in reversed(range(11)):extend(sp,i,ws[i])
 return sp,ws,hmr,w
path=next(parse())[2]
sp,ws,hmr,w=initsp(path)
assert not any('b292' in l.split() for l in d)
z=dict(sim(x,[16707]))[16707]+[M]
for j,u in enumerate(z):
 for k,v0 in enumerate(z[:j+1]):sp.add(u&v0,(16707,j,k))
sign=defaultdict(list)
def append(t,b,pins):
 pins=sorted(set(k for k in pins if k!=36));s0=['NEG','Z','CZ'][len(pins)]
 sign[t].append(s0+''.join(' q'+str(i)for i in pins)+' if '+b)
for name,u in prior().items():
 res=sp.solve(u)
 assert res!=None,name
 for i,j,k in res:
  if i in (0,16707):append(i,name,[j,k])
  else:
   append(i,name,[[18,15][j],k if k<37 else [18,15][k-37]])
labs={4:6111,8:293,9:292,11:523,12:525}
oldmap={4:0,8:1,11:3,12:5}
sp=deepcopy(sf)
for i in range(12,0,-1):
 if i==11:extend(sp,11,[hmr[-1][1]])
 elif i<11:extend(sp,i,ws[i])
 for j,u in hmr:
  if j!=i:continue
  res=sp.solve(u^(old[oldmap[i]] if i in oldmap else 0))
  print('uncompute',i,res);assert res!=None
  name='b'+str(labs[i])
  for t0,k,l in res:
   if t0==0:append(12,name,[k,l])
   else:append(t0,name,[[18,15][k],l if l<37 else [18,15][l-37]])
def cx(j,k):return ('CX q%d q%d'%(j,k))if j!=36 else 'X q%d'%k
def rot(outid,reg,pins):
 h=outid-1
 line=[17049,17112,17083,17154,17134,17188,17168][h]
 z=[cx(k,reg)for typ,i,k in w if typ=='o' and i==h]
 z += [cx(k,reg)for k in pins];z+=['X q%d'%reg]
 return z+[f'Z_POW q{reg} '+d[line].split()[-1]]+z[::-1]
lines=['X q18']+sign[0]
for i,(j,erase,ctl,use,h) in enumerate(path,1):
 if j==1:lines+=['CX q15 q18','SWAP q15 q18']
 if j==2:lines+=['CX q18 q15','SWAP q15 q18']
 if erase:lines+=['HMR q15 b%d'%labs[i]]
 rr=[k for typ,ix,k in w if typ=='v' and ix==i-1]+([18]if use else [])
 ctrl=28 if ctl==10 else 14
 assert ctrl not in rr and rr and rr[0]!=36,rr
 z=(['CX q28 q14']if ctl==6 else [])+[cx(k,rr[0])for k in rr[1:]]
 lines+=z+[f'CCX q{ctrl} q{rr[0]} q15']+z[::-1]
 if h&7:lines+=rot(h&7,15,[])
 if h>>3:lines+=rot(h>>3,15,[18])
 lines+=sign[i]
lines+=['HMR q15 b523']+sign[11]+['HMR q18 b525']+sign[12]
new=d[1:16707]+sign[16707]+d[16707:16991]+lines+d[17201:]
circ=km.Circuit('\n'.join(new)+'\n')
circ.to_file(str(out),format="kmb")
print(len(new),len(lines),circ.num_bits,circ.num_qubits,circ.reaction_depth())
print(hashlib.sha256(out.read_bytes()).hexdigest())
print(sign[16707])

assert hashlib.sha256(out.read_bytes()).hexdigest()=="d174b5ad0d2fbfd60f4af03559b5472be634095168368596e285b7f5d21b6e4b"
