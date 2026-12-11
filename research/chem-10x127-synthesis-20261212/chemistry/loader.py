"""General 7-bit validation loader. Angle table based on Syed Asad Ali's lineage
and corcondor/gvqcc. New synthesis from the table only. No old KMB executed.
"""
from pathlib import Path
import numpy as np,kickmix as km
import shutil,json
base=Path('chemistry');out=base/'C41_check';out.mkdir(exist_ok=True)
src=base/'freeze9_C41_gap.npz';shutil.copyfile(src,out/'submission.npz')
z=np.load(src);w=z['angle_words'];n=len(w);assert n==1346
a=np.zeros((2048,35),np.uint8)
def transform(t):
 for i in range(11):
  view=t.reshape(-1,2,1<<i,35)
  view[:,1]^=view[:,0]
def circuit(k):
 lines=[];undo=[];q=46
 for r in range(6):
  for x in (range(11) if not r else range(11+7*(r-1),11+7*r)):
   lines.append(f'APPEND_TO_REGISTER q{x} r{r}')
  label='selection' if r==0 else 'word_'+str(r-1)
  lines.append(f'REGISTER r{r} "{label}"')
 def basis(bits,limit):
  nonlocal q
  result={}
  for i in range(1,limit):
   b=i&-i
   if i==b:result[i]=bits[b.bit_length()-1];continue
   l,r=result[b],result[i^b]
   lines.append(f'CCX q{l} q{r} q{q}')
   undo.append([f'HMR q{q} b0',f'CZ q{l} q{r} if b0'])
   result[i]=q;q+=1
  return result
 lo=basis(list(range(6)),64)
 hi=basis(list(range(6,11)),22)
 assert q<128
 f=a.copy();words=w[:,k*5:k*5+5].copy()
 if k:words^=w[:,(k-1)*5:k*5]
 f[:n]=((words[:,:,None]>>np.arange(7))&1).reshape(n,35)
 transform(f)
 # Address high=21 contains only two rows. Its unconstrained rows extend
 # the two needed corrections as a function of bit zero alone.
 f[n:]=0
 f=f.reshape(32,64,35)
 for r,c in zip(*np.nonzero(f[0])):
  lines.append(f'CX q{lo[r]} q{c+11}' if r else f'X q{c+11}')
 ranks=[]
 for h in range(1,22):
  for c in np.flatnonzero(f[h,0]):lines.append(f'CX q{hi[h]} q{11+c}')
  m=f[h,1:].T.copy();ops=[];piv=[]
  # Row elimination. Conjugate outputs by exactly the same row operations.
  for col in range(63):
   z0=len(piv);rows=np.flatnonzero(m[z0:,col])
   if not len(rows):continue
   def xor(l,r):
    m[r]^=m[l];ops.append(f'CX q{11+l} q{11+r}')
   start=z0+int(rows[0])
   if start!=z0:xor(start,z0)
   for r in rows:
    if r:xor(z0,z0+int(r))
   piv.append(z0)
  assert not m[len(piv):].any()
  ranks.append(len(piv));lines.extend(ops)
  for j in piv:
   build=[f'CX q{lo[t+1]} q{q}' for t in np.flatnonzero(m[j])]
   lines.extend(build);lines.append(f'CCX q{hi[h]} q{q} q{11+j}');lines.extend(build[::-1])
  lines.extend(ops[::-1])
 for a0 in undo[::-1]:lines.extend(a0)
 circ=km.Circuit('\n'.join(lines));circ.to_file(out/f'angle_k_{k}.kmb',format='kmb')
 paid=int(circ.operation_statistics().num_toffoli_like)
 assert paid==sum(ranks)+len(undo)
 return dict(k=k,qubits=circ.num_qubits,paid=paid,rank=ranks)
if __name__=='__main__':
 rows=[circuit(k) for k in range(15)]
 print('paid per pass',sum(t['paid'] for t in rows),'max Q',max(t['qubits'] for t in rows),flush=True)
 (base/'C41_loader.json').write_text(json.dumps(rows,indent=1))
 from dfthcsos.scoreinfra.circuits import read_circuit_family,recover_words_from_circuits
 rec,layout,cnt=recover_words_from_circuits(read_circuit_family(out),num_vectors=n,num_angles=75,shots_per_address=3,seed=20261212)
 assert np.array_equal(rec,w)
 print('word check',w.size,'equal',cnt)
