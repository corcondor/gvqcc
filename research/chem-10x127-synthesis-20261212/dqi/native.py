"""Paired test on the exact #665/#671 fixtures. Classical preprocessing
and native phase stage are strictly separate. No end-to-end cost claim."""
import sys,random,json,hashlib,collections
from pathlib import Path
import numpy as np,kickmix as km
import fma_screen as gf
D=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def pack(s):
 a=np.asarray(s,dtype=np.uint16).T
 return ((a[:,None,:]>>np.arange(12,dtype=np.uint16)[None,:,None])&1).reshape(a.shape[0]*12,a.shape[1]).astype(bool)
def unpack(a):
 return ((a[:,None]>>np.arange(64,dtype=np.uint64))&1).astype(bool)
def ghosts():
 vals=[]
 for a in range(1,4096):
  y=a;v=0
  for _ in range(12):v^=y;y=gf.mul(y,y)
  if v==1: vals.append(a)
 # Irreducible X^2+X+a. Distinct, hence squarefree.
 return vals
def convert(s,factors,nodes):
 d=gf.samples(s,nodes,False)
 P,NG,skips=gf.rank_flexible(nodes,d,False)
 if not skips:
  gf.counts=collections.Counter()
  M,_=gf.solve(nodes,d,[1]*70,True,True,False,True)
  assert M[0]==P
 gf.counts=collections.Counter()
 N=gf.raw_numerator(P,s)
 assert gf.recover(P,N)==s
 w=len(P)-1
 F=[1]
 for a in factors[:(35-w)//2]:F=gf.times(F,[a,1,1])
 if (35-w)%2:F=gf.times(F,[0,1])
 U=gf.times(P,F);R=gf.times(N,F)
 assert len(U)==36 and U[-1]==1 and gf.recover(U,R)==s
 return U[:-1]+R+[0]*(35-len(R)),w,skips,any(gf.val(P,x)==0 for x in nodes)
def native(c,qin,mask,ph,seed):
 q=km.array([km.q(i) for i in range(c.num_qubits)])
 pub=km.array([km.b(i) for i in range(49140)])
 b=km.array([km.b(i) for i in range(c.num_bits)])
 s=km.Simulator(batch_size=len(ph),seed=seed,debug_print=False,counting_operations=True)
 s.use_same_registers_as(c);s.write_across_shots(q,qin);s.write_across_shots(pub,mask);s.do(c)
 out=s.read_across_shots(q);bits=s.read_across_shots(b)
 err=s.read_phase_flipped_across_shots()!=ph
 return dict(seed=seed,n=len(ph),phase_errors=int(err.sum()),failed=np.flatnonzero(err).tolist(),restore=int(np.any(out[:840]!=qin[:840],axis=0).sum()),scratch=int(np.any(out[840:],axis=0).sum()),public=int(np.any(bits[:49140]!=mask,axis=0).sum()),private=int(np.any(bits[49140:],axis=0).sum()),paid=s.operation_statistics().num_toffoli_like/len(ph))
def main():
 fixtures=D/'fixtures.bin'; path=D/'pn_raw_phase.kmb';prior=json.load(open(D/'parent_receipt.json'))
 assert sha(fixtures)==prior['fixture_sha256']
 assert sha(path)==json.load(open(D/'pn_raw_phase.json'))['output_sha256']
 raw=np.fromfile(fixtures,dtype='<u8').reshape(2,900+51239+2)
 c=km.Circuit.from_file(str(path),format='kmb')
 nodes=list(range(70));fac=ghosts()
 rec=dict(phase_only=True,fixture_sha256=sha(fixtures),runtime=sha(km.__file__),Q=c.num_qubits,panels=[])
 for panel,row in enumerate(raw):
  s=unpack(row[:840]).T.reshape(64,70,12)@(1<<np.arange(12))
  inp=[convert(v.tolist(),fac,nodes) for v in s]
  meta=dict(panel=panel,weights=dict(collections.Counter(v[1] for v in inp)),regular=sum(not v[2] for v in inp),anchor_overlap=sum(v[3] for v in inp))
  print(meta,flush=True)
  qin=np.zeros((c.num_qubits,64),bool);qin[:840]=pack([x[0] for x in inp])
  mask=unpack(row[900:900+49140]);ph=unpack(row[-2:-1])[0]
  for seed in (37,217):
   result=native(c,qin,mask,ph,seed)
   old=set(next(x['phase_error_indices'] for x in prior['panels'] if (x['panel'],x['seed'])==(panel,seed)))
   new=set(result['failed'])
   result.update(meta,cleared=sorted(old-new),created=sorted(new-old),persistent=sorted(old&new))
   rec['panels'].append(result);print(result,flush=True)
   (D/'native.json').write_text(json.dumps(rec,indent=1))
if __name__=='__main__':main()
