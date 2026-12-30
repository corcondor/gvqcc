"""ANGLE verification on 1219 addresses, two directions per bank.
Ring elements map HMR monomial bit masks to packed Boolean functions of address
and direction. Products use monomial union. Tests exact output, workspace,
phase and expected paid for every history. Unsupported syntax fails closed.
"""
import argparse
from pathlib import Path
import hashlib,json,sys,zipfile
from fractions import Fraction
import kickmix as km

HERE=Path(__file__).resolve().parent
N=1219
M=(1<<(2*N))-1
ONE={0:M}
PARENT="cd6d1a50a76d28ac71cc5ed71a893cbb2c6a15c2589111a517b7c0ededf945fb"
NPZ="d21e15b3d4ee11b0f40f8534a8037cf2887e57be07b177f383bbc22175e51c7e"
WORDS="1f83fa82a8ce8c6d2725a28519caffac54e36e4e21d105085c090fad282768c6"
def ensure(ok,why):
 if not ok:raise ValueError(why)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def digest(folder):
 h=hashlib.sha256()
 for i in range(15):h.update((folder/f'angle_k_{i}.kmb').read_bytes())
 npz=folder/'submission.npz'

 with zipfile.ZipFile(npz)as f:
  for key in ('U','W','H2_I','H1_I','Hsym_lower','tree_edges'):h.update(f.read(key+'.npy'))
 return h.hexdigest()
def flat(x):
 return {0:x} if x else {}
def plus(a,b):
 if not a:return b
 if not b:return a
 if a is b:return {}
 if len(b)>len(a):a,b=b,a
 d=a.copy()
 for i,z in b.items():
  v=d.get(i,0)^z
  if v:d[i]=v
  else:d.pop(i,None)
 return d
def times(a,b):
 if not a or not b:return {}
 if a==ONE:return b
 if b==ONE or a is b:return a
 d={}
 for i,y in a.items():
  for j,z in b.items():
   k=i|j;v=d.get(k,0)^(y&z)
   if v:d[k]=v
   else:d.pop(k,None)
 return d
def prob(g):
 if not g:return Fraction(0)
 if g==ONE:return Fraction(1)
 ensure(all(z==M for z in g.values()),"address-dependent classical feed-forward")
 union=0
 for k in g:union|=k
 ensure(union.bit_count()<=16,'unsupported paid guard width')
 s=0;i=union
 while True:
  s+=sum(k&i==k for k in g)%2
  if not i:break
  i=(i-1)&union
 return Fraction(s,1<<union.bit_count())
def notzero(d,bank,label):
 if not d:return
 # Smallest coefficient in a particular address witnesses a failing
 # history with exactly those measurements set, by triangularity.
 nz=0
 for z in d.values():nz|=z
 i=(nz&-nz).bit_length()-1
 m=min((k for k,v in d.items()if (v>>i)&1),key=int.bit_count)
 raise ValueError(f'bank={bank} {label} address={i%N} direction={i//N} HMR_indices_set={[i for i in range(m.bit_length()) if m>>i&1]}')
def inputs(words,k):
 masks=[sum(((i>>j)&1)<<i for i in range(N))for j in range(11)]
 q=[flat(v|(v<<N))for v in masks]
 for j in range(35):
  u=j//7; b=j%7
  lom=sum(((words[75*i+5*(k-1)+u]>>b)&1)<<i for i in range(N))if k else 0
  him=sum(((words[75*i+5*k+u]>>b)&1)<<i for i in range(N))
  q.append(flat(lom|him<<N))
 return q+[{}for _ in range(82)]
def verify_bank(path,words,k):
 c=km.Circuit.from_file(str(path))
 ensure(c.num_qubits<=128 and c.num_qubits>=46,f'bank {k}: width')
 regs={r:[x.id for x in v]for r,v in c.register_data.items()}
 ensure(regs==dict(selection=list(range(11)),**{'word_'+str(i):list(range(11+7*i,18+7*i))for i in range(5)}),f'bank {k}: registers')
 q=inputs(words,k);expected=q.copy()
 for j in range(11,46):
  v=q[j].get(0,0);expected[j]=flat((v>>N)|((v<<N)&M))
 b=[{}for _ in range(c.num_bits)];h=0;p={};active=[ONE];cost=Fraction(0)
 for line,l in enumerate(str(c).splitlines(),1):
  op,*a=l.split()
  if op in ('REGISTER','APPEND_TO_REGISTER'):continue
  enable=active[-1]
  if 'if'in a:
   enable=times(enable,b[int(a[-1][1:])]);a=a[:-2]
  if op=='PUSH_CONDITION':active.append(enable);continue
  if op=='POP_CONDITION':active.pop();continue
  args=[int(t[1:])for t in a]
  if op in ('CCX','CCZ','CSWAP'):cost+=prob(enable)
  if op=='HMR':
   i,j=args
   coin={1<<h:M};h+=1
   p=plus(p,times(times(enable,q[i]),coin))
   b[j]=plus(b[j],times(enable,plus(b[j],coin)))
   q[i]=plus(q[i],times(enable,q[i]))
  elif op=='BIT_INVERT':
   i=args[0];b[i]=plus(b[i],enable)
  elif op in ('Z','CZ','CCZ','NEG','X','CX','CCX'):
   gate=enable;diag=op in ('Z','CZ','CCZ','NEG')
   for i in args if diag else args[:-1]:gate=times(gate,q[i])
   if diag:p=plus(p,gate)
   else:q[args[-1]]=plus(q[args[-1]],gate)
  elif op in ('SWAP','CSWAP'):
   i,j=args[-2:]
   if op=='CSWAP':enable=times(enable,q[args[0]])
   v=times(enable,plus(q[i],q[j]));q[i]=plus(q[i],v);q[j]=plus(q[j],v)
  else:raise ValueError(f'bank={k} line={line} unsupported {op}')
 ensure(active==[ONE],'unclosed scope')
 for j,(a,z)in enumerate(zip(q,expected)):notzero(plus(a,z),k,f'q{j}')
 notzero(p,k,'phase')
 return dict(bank=k,sha256=sha(path),hmr=h,paid=str(cost),width=c.num_qubits,ops=len(c),depth=c.reaction_depth(),transitions=N*2)
def main():
 parser=argparse.ArgumentParser()
 parser.add_argument('folder',type=Path)
 parser.add_argument('--reference',type=Path,help='trusted parent directory overrides the fixed release hashes')
 parser.add_argument('--bank',type=int,choices=range(15))
 a=parser.parse_args()
 import numpy as np
 with np.load((a.folder if a.folder.is_dir() else a.folder.parent)/'submission.npz',allow_pickle=False) as f:
  words=f['angle_words'].astype('uint8').tobytes()
 target=WORDS
 ref=PARENT
 npz_sha=sha((a.folder if a.folder.is_dir() else a.folder.parent)/'submission.npz')
 if a.reference:
  with np.load(a.reference/'submission.npz',allow_pickle=False) as p:
   w=p['angle_words']
   ensure(w.shape==(1219,75) and w.dtype.kind in 'ui' and 0<=w.min() and w.max()<128,'reference table')
   target=hashlib.sha256(w.astype('uint8').tobytes()).hexdigest()
  ref=digest(a.reference)
 else:ensure(npz_sha==NPZ,'wrong release coefficients')
 ensure(hashlib.sha256(words).hexdigest()==target,'wrong reference table')
 if a.bank is None:
  import numpy as np
  with np.load(a.folder/'submission.npz',allow_pickle=False)as f:
   candidate=f['angle_words']
   ensure(candidate.shape==(1219,75) and np.array_equal(candidate,np.frombuffer(words,dtype=np.uint8).reshape(1219,75)),'embedded angle table mismatch')
 if a.bank is not None:
  path=a.folder if a.folder.is_file()else a.folder/f'angle_k_{a.bank}.kmb'
  print(json.dumps(verify_bank(path,words,a.bank)));return
 ident=digest(a.folder)
 rows=[verify_bank(a.folder/f'angle_k_{k}.kmb',words,k)for k in range(15)]
 ensure(ident==digest(a.folder),'family changed during verification')
 cost=sum(Fraction(r['paid'])for r in rows)
 print(json.dumps(dict(status='PASS',submission_sha256=ident,reference_sha256=ref,table_sha256=target,npz_sha256=npz_sha,
  angles_toffoli_per_pass=str(cost),decimal_paid=float(cost),delta_from_R34=str(cost-3052),
  max_angle_width=max(r['width']for r in rows),num_ops=sum(r['ops']for r in rows),
  reaction_depth=sum(r['depth']for r in rows),hmr_per_pass=sum(r['hmr']for r in rows),
  transitions=2*N*len(rows),all_histories=True,banks=rows),indent=2))
if __name__=='__main__':main()

