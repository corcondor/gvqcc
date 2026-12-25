"""Materialize the relaxed-width witnesses without a score claim."""
from pathlib import Path
import json,shutil,sys
import kickmix as km
from prune import compact
from inner import ids
def build(k,h,folder):
 C=json.loads(Path(f'high/release/b{k}_h{h}.json').read_text())
 assert C['bank']==k and C['H']==h
 W=[None,*range(11),17,24,31,38,45,*range(46,46+len(C['prepare']))]
 dst=[q for q in range(11,46)if (q-11)%7!=6]
 def cx(a,b):
  assert b is not None and a!=b
  return f'CX q{a} q{b}' if a!=None else f'X q{b}'
 def expose(a,b):
  i=next(ids(a&~1));s=[cx(W[t],W[i])for t in ids(a^(1<<i))]
  if b>>i&1:b^=a^(1<<i)
  j=next(ids(b&~(1|(1<<i))))
  s+=[cx(W[t],W[j])for t in ids(b^(1<<j))]
  return s,f'q{W[i]} q{W[j]}'
 ops=str(km.Circuit.from_file(f'parent/angle_k_{k}.kmb')).splitlines()[:52]
 tags=[cx(i,i+1)for i in range(16,46,7)]
 ops+=tags
 X=[]
 for j,(a,b) in enumerate(C['prepare']):
  a,b=int(a,16),int(b,16);assert max(a,b)<1<<(17+j)
  s,p=expose(a,b);q=W[17+j]
  ops+=s+[f'CCX {p} q{q}']+s[::-1]
  X.append([f'HMR q{q} b{j}']+s+[f'CZ {p} if b{j}']+s[::-1])
 for a,b,c in C['outputs']:
  s,p=expose(int(a,16),int(b,16))
  d=[dst[t] for t in ids(int(c,16))]
  s+=[cx(d[0],t)for t in d[1:]]
  ops+=s+[f'CCX {p} q{d[0]}']+s[::-1]
 for q,z in zip(dst,C['linear']):
  ops.extend(cx(W[t],q)for t in ids(int(z,16)))
 for s in reversed(X):ops+=s
 ops+=tags
 v=compact(km.Circuit('\n'.join(ops)+'\n'))
 assert v.num_qubits==h+36
 v.to_file(str(folder/f'angle_k_{k}.kmb'),format='kmb')
 print(k,h,len(v),v.num_qubits,flush=True)
if __name__=='__main__':
 folder=Path(sys.argv[1]);folder.mkdir(exist_ok=True)
 for k in range(15):
  if k in (1,5,7,11):build(k,128 if k==5 else 127,folder)
  else:shutil.copyfile(Path('zero/wide/bank0_130q.kmb')if not k else Path(f'cand/angle_k_{k}.kmb'),folder/f'angle_k_{k}.kmb')
 shutil.copyfile('cand/submission.npz',folder/'submission.npz')
