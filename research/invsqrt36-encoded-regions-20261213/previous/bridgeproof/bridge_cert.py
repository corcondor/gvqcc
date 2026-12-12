"""Verify bridge parity witnesses on the listed valid inputs.
Default location: below the folder with bridge_pair36.kmb, bridge_chain36.kmb and base.
Optionally provide the folder as the first argument. Add --build to regenerate.
"""
import sys, pathlib, json, subprocess, hashlib, struct, math
from itertools import combinations
import kickmix
import numpy as np
folder=pathlib.Path(next((a for a in sys.argv[1:] if not a.startswith('--')),'..'))
sys.path.insert(0,str(folder/'base'))
import sym
HERE=pathlib.Path(__file__).resolve().parent
hashes={'pair':'5ffdcf1bb170b4090187b9f0465d188fc0bb61e3b95f40cb681eab3c00460625',
        'chain':'4715e2c410e7ca016939378e5014d57079b9d86df9d5128d4a065b4c08acbd96'}
def projected(v,ids):
 return int.from_bytes(np.packbits(np.unpackbits(np.frombuffer(v.to_bytes((sym.N+7)//8,'little'),dtype=np.uint8),bitorder='little')[ids],bitorder='little'),'little')
def obtain(kind):
 p=folder/f'bridge_{kind}36.kmb'
 assert hashlib.sha256(p.read_bytes()).hexdigest()==hashes[kind]
 s=str(kickmix.Circuit.from_file(str(p))).splitlines()[23:]
 end=9595 if kind=='pair' else 10811+374
 n=1 if kind=='pair' else 11
 cuts={9469+159*j:j for j in range(n)}
 X=sym.State();X.apply(s[:9469])
 # Affine operations and HMR resets introduce no new data directions.
 # Each PUSH_CONDITION section has identity data action, and acts via
 # affine changes of coordinates and diagonal gates only.
 ops=[];starts=[]
 i=9469
 while i<end:
  op=s[i].split()[0]
  if i in cuts:
   assert s[i]==f'HMR q9 b{2213+12*cuts[i]}'
   assert all(not m for f in X.q for m in f)
   starts.append((i,len(ops),[f.get(frozenset(),0) for f in X.q]))
  if op=='PUSH_CONDITION':
   j=s.index('POP_CONDITION',i)
   assert all(r.split()[0] in ('CX','X','SWAP','CZ','CCZ','NEG','Z') for r in s[i+1:j])
   before=X.q.copy()
   X.apply(s[i:j+1]);assert X.q==before
   i=j+1;continue
  assert op in ('CX','X','SWAP','CCX','HMR','Z','CZ','CCZ','NEG','BIT_INVERT')
  if op in ('CX','X','SWAP','CCX','HMR'):assert ' if ' not in s[i]
  X.apply([s[i]])
  if op=='CCX':
   v=X.q[int(s[i].split()[-1][1:])]
   assert not any(v);ops.append(v.get(frozenset(),0))
  i+=1
 assert i==end and len(starts)==n
 for i,idx,q in starts:
  yield i,end,[sym.ALL]+q[:9]+q[10:]+ops[idx:],q[9]
def build(U,y):
 ids=np.random.default_rng(1149).choice(sym.N,12288,replace=False)
 stream=struct.pack('<ii',len(ids),len(U)-1)+b''.join(projected(v,ids).to_bytes(len(ids)//8,'little') for v in U+[y])
 rank,z,*mask=map(int,subprocess.check_output([str(HERE/'quadratic')],input=stream).split())
 assert z>=0
 return dict(sample_size=len(ids),quadratic_rank=rank,augmented_rank=rank+1,
  witness_inputs=[int(ids[k])+1 for k in mask])
def verify(U,y,record):
 ids=np.array(record['witness_inputs'])-1
 assert min(ids)>=0 and max(ids)<sym.N and len(set(ids))==len(ids)
 V=[projected(x,ids) for x in U]
 assert projected(y,ids).bit_count()%2
 n=0
 for i,u in enumerate(V):
  for j in range(i,len(V)):
   if i==j and j>0:continue
   assert (u&V[j]).bit_count()%2==0
   n+=1
 assert n==len(V)+math.comb(len(V)-1,2)
 return n
def run():
 for kind in ('pair','chain'):
  dest=HERE/f'{kind}_dual.json'
  generate='--build' in sys.argv
  data=[] if generate else json.loads(dest.read_text())['tests']
  for j,(i,end,U,y) in enumerate(obtain(kind)):
   if generate:data.append(dict(cut=i,end_exclusive=end,signal_count=len(U)-1,**build(U,y)))
   r=data[j]
   assert r['cut']==i and r['end_exclusive']==end and r['signal_count']==len(U)-1
   n=verify(U,y,r)
   print('PASS',kind,i,'witness size',len(r['witness_inputs']),'monomials',n,flush=True)
  if generate:dest.write_text(json.dumps(dict(sha256=hashes[kind],tests=data),indent=1)+'\n')
if __name__=='__main__':run()
