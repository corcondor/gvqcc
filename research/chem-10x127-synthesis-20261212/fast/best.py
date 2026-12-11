"""Adaptive span for the new 127-row correction. See fast/README_JA.md.
Original circuit builder Syed Asad Ali. Uses only reversible GF(2) gates.
"""
from reduced import *
def grow(ds,rng,b0,limit):
 B=[ALL]+X.copy();steps=[(1,1<<(j+1)) for j in range(6)]
 W=Echelon(B)
 while len(B)<b0:
  l,m=[rng.randrange(1,1<<len(B)) for _ in range(2)]
  x=val(B,l)&val(B,m)
  if not W.add(x,1<<len(B))[0]:continue
  steps.append((l,m));B.append(x)
 G=Echelon(B+ds)
 while len(W.data)<len(G.data):
  b=len(B)
  # Kernel of the multiplication by an element of W modulo G.
  for _ in range(min(limit,1<<max(1,b-2))):
   l=rng.randrange(1,1<<b);a=val(B,l);quo=Echelon([]);opt=None
   for j,t in enumerate(B):
    r=G.solve(a&t)[0]
    rem,m=quo.add(r,1<<j)
    if not rem:
     x=a&val(B,m)
     if W.solve(x)[0]:
      opt=(l,m,x);break
   if opt:break
  if not opt:return None
  l,m,x=opt;W.add(x,1<<b);steps.append((l,m));B.append(x)
 return B,steps
def plan2(masks,p,k,b0,limit):
 basis,ds,y=decomp(masks)
 for seed in range(70,650):
  rng=random.Random(123489+k+seed*100)
  cand=grow(ds,rng,b0,limit)
  if not cand:continue
  B,steps=cand
  # Change coordinates inside each of the q6 and q8 blocks separately.
  def tryone(d,v):
   z,m=Echelon(B+[d&a for a in B]).solve(v)
   if z:return None
   return m&((1<<len(B))-1),m>>len(B)
  d0=ds[:];y0=y[:];base=basis[:]
  for i in range(len(ds)):
   if tryone(ds[i],y[i]) and (i!=0 or len(Echelon(B+[ds[i]&a for a in B]).data)==64):continue
   for turn in range(50):
    j=rng.randrange(*((4,len(ds)) if i<2 else (2,len(ds))))
    if i==j:continue
    ds[i]^=ds[j];y[i]^=y[j]^(ds[j] if i<2 else 0);basis[j]^=basis[i]
    if tryone(ds[i],y[i]) and (i!=0 or len(Echelon(B+[ds[i]&a for a in B]).data)==64):break
  params=[tryone(d,v) for d,v in zip(ds,y)]
  if all(params) and (not any(p) or len(Echelon(B+[ds[0]&a for a in B]).data)==64):
   return basis,ds,B,steps,params
  ds=d0;y=y0;basis=base
 return None
def emit2(masks,phases,k,b0,limit):
 for size in range(b0,22):
  planning=plan2(masks,phases,k,size,limit)
  if planning:break
 assert planning
 basis,ds,B,steps,params=planning
 W=Echelon(B)
 seq=['CCX q7 q6 q46','CX q8 q46','CCX q10 q46 q47'];erase=[]
 for j,(l,m) in enumerate(steps):
  q=48+j
  if j<6:
   seq.append(f'CCX q47 q{j} q{q}')
   erase.append([f'HMR q{q} b0',f'CZ q47 q{j} if b0'])
   continue
  c=frombasis(l,47,113)+frombasis(m,47,114)
  seq+=c+[f'CCX q113 q114 q{q}']+c[::-1]
  erase.append(c+[f'HMR q{q} b0','CZ q113 q114 if b0']+c[::-1])
 for i,(output,d,(c0,c1)) in enumerate(zip(basis,ds,params)):
  ctrl=8 if i<2 else 6
  setup=frombasis(W.get(d),47,111)+[f'CX q{ctrl} q112']+frombasis(c1,47,112)
  seq+=setup+['CCX q111 q112 q115']
  if i==0 and any(phases):
   # active HMR correction as a single linear solve for Z and CZ controls.
   # Two copies of the 64 rows stand for q8=0 and q8=1.
   def pair(t):return t|(t<<64)
   controls=[(f'CZ q8 q{47+j}',v<<64) for j,v in enumerate(B)]
   extra=val(B,c1)&d
   controls+=[(f'CZ q115 q{47+j}',(pair(extra)^(d<<64))&pair(v)) for j,v in enumerate(B)]
   controls+=[(f'Z q{47+j}',pair(v)) for j,v in enumerate(B)]
   controls+=[(f'CZ q{47+j} q{47+t}',pair(v&B[t])) for j,v in enumerate(B) for t in range(j)]
   sysmat=Echelon([v for _,v in controls])
   for coin,p in enumerate(phases):
    if not p:continue
    assert p&((1<<1280)-1)==0 and (p>>1344)==(p>>1280&3)
    r=sysmat.get(((p>>1280)&ALL)<<64)
    seq.extend([controls[j][0]+f' if b{coin}' for j in bits(r)])
  shift=frombasis(c0,47,115)
  seq+=shift+[f'CX q115 q{11+j}' for j in bits(output)]+shift[::-1]
  seq+=['HMR q115 b0','CZ q111 q112 if b0']+setup[::-1]
 for x in erase[::-1]:seq+=x
 seq+=['HMR q47 b0','CZ q10 q46 if b0','CX q8 q46','HMR q46 b0','CZ q7 q6 if b0']
 return seq,len(B),len(ds)
def worker(args):
 k,b0,limit=args;root=Path('fast');out=root/'C41_best'
 w=np.load(out/'submission.npz')['angle_words'];T=table(w)+[[0]*35]
 lines,m,p=obtain(k,T);gates,num,rank=emit2(m,p,k,b0,limit)
 new=km.Circuit('\n'.join(lift(lines)+gates));paid=int(new.operation_statistics().num_toffoli_like)
 old=sum(x.startswith('CCX ') for x in lines);assert paid==old+1+num+rank
 new.to_file(out/f'angle_k_{k}.kmb',format='kmb')
 row=dict(bank=k,old=old,rank=rank,low_basis=num,new=paid);print(row,flush=True);return row
def go(b0=13,limit=2000):
 import multiprocessing as mp
 root=Path('fast');out=root/'C41_best';out.mkdir(exist_ok=True)
 shutil.copyfile(root/'C41_fast/submission.npz',out/'submission.npz')
 stats=json.loads((root/'final_stats.json').read_text())
 todo=[]
 for row in stats:
  k=row['bank']
  if row['low_basis']>42:todo.append((k,b0,limit))
  else:shutil.copyfile(root/'C41_final'/f'angle_k_{k}.kmb',out/f'angle_k_{k}.kmb')
 with mp.Pool(4) as pool:
  for record in pool.map(worker,todo):
   stats[record['bank']]=record
 print('total',sum(t['new'] for t in stats),flush=True)
 (root/'best_stats.json').write_text(json.dumps(stats,indent=1))
 from dfthcsos.scoreinfra.circuits import read_circuit_family,recover_words_from_circuits
 w=np.load(out/'submission.npz')['angle_words']
 yy,_,cnt=recover_words_from_circuits(read_circuit_family(out),num_vectors=len(w),num_angles=75,shots_per_address=4,seed=20261212)
 assert np.array_equal(yy,w);print('checked',yy.size,cnt)
if __name__=='__main__':go(*[int(x) for x in sys.argv[1:]])
