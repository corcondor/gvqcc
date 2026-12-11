"""Reduce multiplicative complexity on the extra 127 rows. Syed Asad Ali
(original circuit builder); see NOTICE_changes.txt and the accompanying report.
"""
from extend import *
from functools import reduce
from operator import xor
import random,sys
ALL=(1<<64)-1
X=[sum(1<<i for i in range(64) if i>>j&1) for j in range(6)]
def bits(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
def val(B,x):return reduce(xor,(B[i] for i in bits(x)),0)
LIN=[val(X,i) for i in range(64)]
class Echelon:
 def __init__(self,B):
  self.data={}
  for i,x in enumerate(B):self.add(x,1<<i)
 def solve(self,x,c=0):
  while x:
   key=x.bit_length()
   if key not in self.data:break
   u,y=self.data[key];x^=u;c^=y
  return x,c
 def add(self,x,c):
  x,c=self.solve(x,c)
  if x:self.data[x.bit_length()]=x,c
  return x,c
 def get(self,x):
  a,c=self.solve(x);assert not a
  return c
def make(B,goal,rng):
 # Build span of goal with H-gated linear combinations times 6-bit affine forms.
 steps=[];W=Echelon(B);G=Echelon(goal+B)
 while len(W.data)<len(G.data):
  order=list(range(1,64));rng.shuffle(order)
  rescue=None;opt=None
  # W -> (product by l mod G). A kernel gives a product in G.
  for l in order:
   a=LIN[l];quot=Echelon([])
   for i,b in enumerate(B):
    row=a&b
    r=G.solve(row)[0]
    if r and rescue is None:rescue=(l,1<<i,row)
    rem,m=quot.add(r,1<<i)
    if rem:continue
    x=a&val(B,m)
    if W.solve(x)[0]:
     opt=(l,m,x);break
   if opt:break
  l,m,x=opt or rescue
  W.add(x,1<<len(B));G.add(x,1<<len(B));B.append(x);steps.append((l,m))
 return steps
def decomp(masks):
 def word(a):return sum(((t>>a)&1)<<i for i,t in enumerate(masks))
 u,v,t=[[word(start+j) for j in range(n)] for start,n in [(1216,64),(1280,64),(1344,2)]]
 cols=diff(u,v);base=[];e=Echelon([])
 for b in t+diff(t,v[:2])+cols:
  if e.add(b,1<<len(base))[0]:base.append(b)
 assert len(base)>=4 and base[:2]==t
 def transpose(a):return [sum(((e.get(t)>>i)&1)<<j for j,t in enumerate(a)) for i in range(len(base))]
 # Some static output directions of V might not be in span of D.
 assert all(not e.solve(x)[0] for x in v)
 ds=transpose(cols);y=transpose(v);y[0]^=ds[0];y[1]^=ds[1]
 return base,ds,y
def plan(masks,phases,k,trials=1):
 basis,ds,y=decomp(masks)
 extra=list({p>>1280&ALL for p in phases if p})
 assert all((p>>1344)==(p>>1280&3) for p in phases)
 best=None
 for seed in range(trials):
  rng=random.Random(47891+k+seed*100)
  B=[ALL]
  steps=make(B,ds+extra,rng)
  # Add a missing coordinate only when W+dW cannot represent the offset.
  while True:
   params=[]
   for d,v in zip(ds,y):
    w,m=Echelon(B+[d&a for a in B]).solve(v)
    if w:break
    params.append((m&((1<<len(B))-1),m>>len(B)))
   else:break
   steps+=make(B,[v],rng)
  if best is None or len(B)<len(best[0]):best=(B,steps,params)
 return basis,ds,best
def frombasis(mask,offset,t):
 return [f'CX q{j+offset} q{t}' for j in bits(mask)]
def emit(masks,phases,k,trials):
 basis,ds,(B,steps,params)=plan(masks,phases,k,trials)
 assert len(B)<=64
 W=Echelon(B)
 seq=['CCX q7 q6 q46','CX q8 q46','CCX q10 q46 q47'];erase=[]
 for j,(l,m) in enumerate(steps):
  q=48+j
  c=frombasis(l,0,113)+frombasis(m,47,114)
  seq+=c+[f'CCX q113 q114 q{q}']+c[::-1]
  erase.append(c+[f'HMR q{q} b0','CZ q113 q114 if b0']+c[::-1])
 for coin,p in enumerate(phases):
  if not p:continue
  assert p&((1<<1280)-1)==0
  for j in bits(W.get((p>>1280)&ALL)):
   seq.append(f'CZ q8 q{47+j} if b{coin}')
 for i,(output,d,(c0,c1)) in enumerate(zip(basis,ds,params)):
  ctrl=8 if i<2 else 6
  setup=frombasis(W.get(d),47,111)+[f'CX q{ctrl} q112']+frombasis(c1,47,112)
  seq+=setup+['CCX q111 q112 q115']
  shift=frombasis(c0,47,115)
  seq+=shift+[f'CX q115 q{11+j}' for j in bits(output)]+shift[::-1]
  seq+=['HMR q115 b0','CZ q111 q112 if b0']+setup[::-1]
 for x in erase[::-1]:seq+=x
 seq+=['HMR q47 b0','CZ q10 q46 if b0','CX q8 q46','HMR q46 b0','CZ q7 q6 if b0']
 return seq,len(B),len(ds)
def obtain(k,T):
 lines=circ(k);u,v=T[k-1],T[k];a,p,_=run(lines,u,1346);b,q,_=run(lines,v,1346)
 m=diff(a,v);assert m==diff(b,u) and p==q
 return lines,m,p
def main(trials):
 root=Path('fast');out=root/'C41_reduced';out.mkdir(exist_ok=True)
 shutil.copyfile(root/'C41_fast/submission.npz',out/'submission.npz')
 w=np.load(out/'submission.npz')['angle_words'];T=table(w)+[[0]*35];stats=[]
 for k in range(15):
  lines,m,p=obtain(k,T);gates,num,rank=emit(m,p,k,trials)
  new=km.Circuit('\n'.join(lift(lines)+gates));paid=int(new.operation_statistics().num_toffoli_like)
  old=sum(x.startswith('CCX ') for x in lines);assert paid==old+1+num+rank
  new.to_file(out/f'angle_k_{k}.kmb',format='kmb')
  row=dict(bank=k,old=old,rank=rank,low_basis=num,new=paid);stats.append(row);print(row,flush=True)
 print('total',sum(t['new'] for t in stats),flush=True)
 (root/'reduced_stats.json').write_text(json.dumps(stats,indent=1))
 from dfthcsos.scoreinfra.circuits import read_circuit_family,recover_words_from_circuits
 yy,_,cnt=recover_words_from_circuits(read_circuit_family(out),num_vectors=len(w),num_angles=75,shots_per_address=4,seed=20261212)
 assert np.array_equal(yy,w);print('checked',yy.size,cnt)
if __name__=='__main__':main(int(sys.argv[1]))
