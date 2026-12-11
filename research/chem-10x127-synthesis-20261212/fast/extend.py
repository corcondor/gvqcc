"""Syed Asad Ali (original circuit builder), corcondor/gvqcc C45-3185.
New 127-row group extension using signed Givens words, HMR corrections and
conditional expansion. Work on the original address range plus 127 rows.
"""
from gauge import *
import json,shutil,re
def lift(lines):
 last=-1;out=[]
 for line in lines:
  if line.startswith('HMR '):last+=1
  if ' b0' in line:line=line.replace(' b0',' b'+str(last))
  out.append(line)
 return out
def compile_tail(masks,phases):
 # h = q10 AND (q8 XOR (q7 AND q6)). On addresses <1346 this equals [a>=1216].
 seq=['CCX q7 q6 q46','CX q8 q46','CCX q10 q46 q47']
 erase=[]
 def tri(x,y,r):
  seq.append(f'CCX q{x} q{y} q{r}')
  erase.append([f'HMR q{r} b0',f'CZ q{x} q{y} if b0'])
 for j in range(1,64):
  b=j&-j;tri(47+(j^b),b.bit_length()-1,47+j)
 # Change monomials to indicators in place.
 cx=[]
 for b in (1,2,4,8,16,32):
  for j in range(64):
   if j&b:cx.append(f'CX q{47+j} q{47+(j^b)}')
 seq+=cx
 for coin,phase in enumerate(phases):
  assert not phase&((1<<1280)-1)
  if not phase:continue
  for j in range(64):
   u=phase>>(1280+j)&1;v=phase>>(1344+j)&1 if j<2 else u
   # q8 gates both rows; 1+q6 gates only 1280..1343.
   if v:seq.append(f'CZ q8 q{47+j} if b{coin}')
   if u^v:seq.extend([f'Z q{47+j} if b{coin}',f'CZ q6 q{47+j} if b{coin}'])
 assert len(masks)==35 and not (comb(masks)&((1<<1219)-1))
 def word(a):return sum(((t>>a)&1)<<i for i,t in enumerate(masks))
 u,v,t=[[word(start+j) for j in range(n)] for start,n in [(1216,64),(1280,64),(1344,2)]]
 # Choose a basis of differences. First two directions get q8, others q6.
 diffcols=diff(u,v); piv={};base=[]
 def solve(x):
  r=0
  while x:
   key=x.bit_length()
   if key not in piv:
    piv[key]=x,r^(1<<len(base));base.append(xor_orig);return 1<<(len(base)-1)
   v0,w0=piv[key];x^=v0;r^=w0
  return r
 for xor_orig in t+diff(t,v[:2])+diffcols:solve(xor_orig)
 assert len(base)>=4 and all(solve(b)==1<<i for i,b in enumerate(base))
 D=[solve(y) for y in diffcols]
 for j in (0,1):assert sum(b for i,b in enumerate(base[:2]) if D[j]>>i&1)==t[j]
 def apply(x,func):
  while x:
   a=x&-x;x^=a;func(a.bit_length()-1)
 for j in range(64):
  y=v[j]
  for i,b in enumerate(base[:2]):
   if D[j]>>i&1:y^=b
  apply(y,lambda idx:seq.append(f'CX q{47+j} q{11+idx}'))
 for i,b in enumerate(base):
  ctrl=8 if i<2 else 6
  c=[f'CX q{47+j} q111' for j,m in enumerate(D) if m>>i&1]
  seq+=c;seq.append(f'CCX q{ctrl} q111 q112')
  apply(b,lambda idx:seq.append(f'CX q112 q{11+idx}'))
  seq.extend(['HMR q112 b0',f'CZ q{ctrl} q111 if b0']);seq+=c[::-1]
 seq+=cx[::-1]
 for gates in erase[::-1]:seq+=gates
 seq+=['HMR q47 b0','CZ q10 q46 if b0','CX q8 q46','HMR q46 b0','CZ q7 q6 if b0']
 return seq,len(base)
def go():
 root=Path('fast');out=root/'C41_fast';out.mkdir(exist_ok=True)
 z=dict(np.load('chemistry/freeze9_C41_gap.npz'));w=np.load(root/'words.npy')
 z['angle_words']=w
 # Match the U metadata to the chosen signs, even though the benchmark decodes words.
 z['U']=reconstruct_u_vectors(w[76:]/64,z['tree_edges']).reshape(10,127,76)
 np.savez_compressed(out/'submission.npz',**z)
 n=len(w);T=table(w)+[[0]*35]
 stats=[]
 for k in range(15):
  lines=circ(k);u=T[k-1];v=T[k]
  a,p,_=run(lines,u,n);b,q,_=run(lines,v,n)
  m=diff(a,v);assert m==diff(b,u) and p==q
  gates,rank=compile_tail(m,p)
  new=km.Circuit('\n'.join(lift(lines)+gates))
  paid=int(new.operation_statistics().num_toffoli_like)
  old=sum(x.startswith('CCX ') for x in lines)
  assert paid==old+65+rank
  new.to_file(out/f'angle_k_{k}.kmb',format='kmb')
  row=dict(bank=k,old=old,rank=rank,new=paid,phase_coins=sum(map(bool,p)))
  stats.append(row);print(row,flush=True)
 (root/'stats.json').write_text(json.dumps(stats,indent=2))
 print('total',sum(t['new'] for t in stats),flush=True)
 from dfthcsos.scoreinfra.circuits import read_circuit_family,recover_words_from_circuits
 yy,_,cnt=recover_words_from_circuits(read_circuit_family(out),num_vectors=n,num_angles=75,shots_per_address=4,seed=20261212)
 assert np.array_equal(yy,w)
 print('checked',yy.size,cnt)
if __name__=='__main__':go()
