"""Physical polynomial matrix accumulation. Actual public W (#622) and rank42 tensor (#620).
Local arbitrary dirty output ABI. Optional HMR erasure with phase compensation.
No complete DQI splice or score claim."""
from costs import options,cost
from gl_search import opts_gl
from reset_fiber import W,gf,mul,inv,add,pmul,transfer
from functools import reduce,lru_cache
from pathlib import Path
import json,hashlib
import numpy as np
import kickmix as km
S=[112,135,197,330,332,419,484,668,678,731,831,866,1040,1488,1587,1592,1634,1704,1803,1868,1890,1906,2054,2224,2380,2480,2582,2608,2640,2709,2765,2838,2916,2919,2940,2981,3029,3040,3188,3326,3420,4050]
PAIRS=[(i,j) for i in range(12) for j in range(i,12)]
def form(a):return sum(((a>>i&1)*(a>>j&1))<<k for k,(i,j) in enumerate(PAIRS))
piv={}
for i,a in enumerate(S):
 x=form(a);c=1<<i
 while x:
  j=x.bit_length()-1
  if j not in piv:piv[j]=(x,c);break
  y,d=piv[j];x^=y;c^=d
 else:raise AssertionError('dependent')
def coord(x):
 c=0
 while x:
  j=x.bit_length()-1;y,d=piv[j];x^=y;c^=d
 return c
cs=[coord(sum(((gf(1<<i,1<<j)>>b)&1)<<k for k,(i,j) in enumerate(PAIRS))) for b in range(12)]
TENSOR=[(a,a,sum(((c>>i)&1)<<b for b,c in enumerate(cs))) for i,a in enumerate(S)]
for i in range(12):
 for j in range(12):assert reduce(int.__xor__,(w for a,b,w in TENSOR if a>>i&1 and b>>j&1),0)==gf(1<<i,1<<j)
def bits(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
@lru_cache(None)
def scl(c):return [sum(((gf(1<<j,c)>>i)&1)<<j for j in range(12)) for i in range(12)]
def powers(x,n):
 a=[1]
 for _ in range(1,n):a.append(mul(a[-1],x))
 return a
@lru_cache(None)
def lag(n):
 ans=[]
 for x in range(n):
  p=[1];d=1
  for y in range(n):
   if x==y:continue
   p=pmul(p,[y,1]);d=mul(d,x^y)
  ans.append([mul(a,inv(d)) for a in p])
 return ans
def layout(l,r,project):
 banks={};p=0
 for side,k in ((0,r),(1,l),(2,l+r)):
  for i in range(2):
   for j in range(2):
    if side==2 and (i,j) not in project:continue
    n=k+1-i-j
    banks[(side,i,j)]=list(range(p,p+12*n,12));p+=12*n
 return banks,p
def poly_eval_mask(T,x,common,banks,Wmid):
 rows=[0]*12
 for d,v,wp,key in T:
  assert v
  c=1 if wp==common else evalpoly(Wmid,x)
  for base,s in zip(banks[key],powers(x,d+1)):
   for i,r in enumerate(scl(mul(c,s))):rows[i]^=r<<base
 return rows
def evalpoly(p,x):
 y=0
 for a in reversed(p):y=mul(y,x)^a
 return y
def outmask(poly,w,outs,banks):
 mask=0
 for i,j in outs:
  for base,c in zip(banks[(2,i,j)],poly):mask^=mul(c,w)<<base
 return mask
def parity(mask):
 ix=list(bits(mask));assert ix
 return ix[0],[f'CX q{k} q{ix[0]}' for k in ix[1:]]
def compile_plan(l,r,s,mode,project):
 k=l+r;Wmid=W[s+l-1];banks,q=layout(l,r,project);assert q<=900,q
 opts=options(l,r)+[opts_gl(l,r)[1]]
 opts=[(sum(cost(a,b) for a,b,o in z[3] if set(o)&project),z) for z in opts if (z[1]=='classical')==(mode=='classical')]
 expected,plan=min(opts,key=lambda t:t[0]);terms=plan[3]
 g=[];products=[];pc=0
 for A,B,outs in terms:
  outs=[o for o in outs if o in project]
  if not outs or not A or not B:continue
  assert all(t[1] for t in A|B)
  aw=min(t[2] for t in A);bw=min(t[2] for t in B);assert aw+bw<=1
  n=cost(A,B);assert n
  for x in range(n):
   aa=poly_eval_mask(A,x,aw,banks,Wmid);bb=poly_eval_mask(B,x,bw,banks,Wmid)
   p=lag(n)[x]
   if aw+bw:p=pmul(p,Wmid)
   for u,v,w in TENSOR:
    a=reduce(int.__xor__,(aa[i] for i in bits(u)),0);b=reduce(int.__xor__,(bb[i] for i in bits(v)),0);z=outmask(p,w,outs,banks)
    assert a and b and not(a&b or a&z or b&z)
    if not z:continue
    u0,ag=parity(a);v0,bg=parity(b);t,*targets=bits(z)
    pre=ag+bg+[f'CX q{t} q{j}' for j in targets]
    g+=pre+[f'CCX q{u0} q{v0} q{t}']+pre[::-1]
    products.append((a,b,z))
   pc+=1
 assert pc==expected
 assert len(products)==42*pc,(len(products),42*pc)
 return g,products,banks,q,Wmid,expected,plan[1]
def reference(state,l,r,banks,Wmid,project):
 out=state.copy()
 def get(key):return [sum(int(state[p+j])<<j for j in range(12)) for p in banks[key]]
 for i,j in project:
  v=add(pmul(get((0,i,0)),get((1,0,j))),pmul(Wmid,pmul(get((0,i,1)),get((1,1,j)))))
  for p,w in zip(banks[(2,i,j)],v):
   for b in bits(w):out[p+b]^=True
 return out
def make_erase(g,products,banks):
 out=[p+j for key,ps in banks.items() if key[0]==2 for p in ps for j in range(12)]
 coin={q:i for i,q in enumerate(out)};scratch=len(out);gs=g+[f'HMR q{q} b{i}' for q,i in coin.items()]
 for a,b,z in products:
  u,ag=parity(a);v,bg=parity(b);gs+=ag+bg+[f'BIT_STORE0 b{scratch}']+[f'BIT_INVERT b{scratch} if b{coin[q]}' for q in bits(z)]+[f'CZ q{u} q{v} if b{scratch}']+(ag+bg)[::-1]
 gs+=[f'BIT_STORE0 b{scratch}']
 return gs,out
def write_circ(gs,name):
 p=Path(name+'.kmx');p.write_text('\n'.join(gs)+'\n');circ=km.Circuit.from_file(p,format='kmx');circ.to_file(name+'.kmb',format='kmb');return km.Circuit.from_file(name+'.kmb',format='kmb')
def test(l,r,s,project,mode,erase=False):
 g,products,banks,q,w,field_count,formula=compile_plan(l,r,s,mode,project)
 name=f'merge_{l}_{r}_{len(project)}_{mode}'+('_erase' if erase else '')
 out=[]
 if erase:g,out=make_erase(g,products,banks)
 circ=write_circ(g,name);assert circ.num_qubits==q
 qb=km.array([km.q(i) for i in range(q)])
 rng=np.random.default_rng(20261203);paid=0;shots=1024
 for group in range(4):
  n=256;data=rng.integers(0,2,(q,n),dtype=np.uint8).astype(bool)
  for j in range(0,n,31):data[:12*(l+r)*4,j]=False
  for j in range(1,n,31):data[12*(l+r)*4:,j]=False
  expect=np.stack([reference(data[:,j],l,r,banks,w,project) for j in range(n)],axis=1)
  sim=km.Simulator(batch_size=n,seed=623100+group,counting_operations=True,debug_print=False);sim.use_same_registers_as(circ);sim.write_across_shots(qb,data);sim.do(circ)
  got=sim.read_across_shots(qb);phase=sim.read_phase_flipped_across_shots();paid+=int(sim.operation_statistics().num_toffoli_like)
  if erase:
   bits_=sim.read_across_shots(km.array([km.b(i) for i in range(len(out))]));want_phase=np.logical_xor.reduce(data[out,:]&bits_,axis=0);expect[out,:]=False
  else:want_phase=np.zeros(n,dtype=bool)
  assert np.array_equal(expect,got) and np.array_equal(phase,want_phase),(name,group)
 assert paid==shots*42*field_count
 receipt=dict(name=name,q=q,l=l,r=r,start=s,split_weight=w,projection=sorted(project),mode=mode,formula=formula,field_products=field_count,paid=paid/shots,extra_quantum_wires=0,ops=len(g),native_shots=shots,native_value_phase_errors=0,erase=erase,sha256=hashlib.file_digest(open(name+'.kmb','rb'),'sha256').hexdigest())
 print(json.dumps(receipt),flush=True);return receipt
if __name__=='__main__':
 P=set((i,j) for i in range(2) for j in range(2));receipts=[]
 for mode in ('classical','strassen'):receipts.append(test(4,5,18,P,mode))
 receipts.append(test(4,5,18,P,'strassen',True))
 for mode in ('classical','strassen'):receipts.append(test(4,6,18,{(0,0),(0,1),(1,0)},mode))
 Path('merge_receipt.json').write_text(json.dumps(receipts,indent=2)+'\n')
