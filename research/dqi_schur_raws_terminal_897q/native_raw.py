"""Native KickMix raw-syndrome replay on original selected and broad panels."""
import sys, json, hashlib
from pathlib import Path
import numpy as np, kickmix as km
p,fixture=map(Path,sys.argv[1:3]);out=p.with_suffix('.native.json');sha=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
assert sha(Path(km.__file__))=='d965e0ad42e7e3a147d4b28d6971a517f772dd79795cfc364be2fe9ffe3a7b80'
raw=np.fromfile(fixture,dtype='<u8').reshape(2,900+51239+2);n=64
unpack=lambda x:((x[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(bool)
c=km.Circuit.from_file(str(p),format='kmb');assert c.num_qubits==897
qs=km.array([km.q(i) for i in range(c.num_qubits)]);pub=km.array([km.b(i) for i in range(49140)]);bs=km.array([km.b(i) for i in range(c.num_bits)])
res={'scope':'Native KickMix 1.0.0; 64 parent-selected regular-chart raw-S inputs + 64 broad raw-S inputs; no official verifier','sha256':sha(p),'runtime_sha256':sha(Path(km.__file__)),'fixture_sha256':sha(fixture),'Q':c.num_qubits,'ops':len(c),'panels':[]}
for panel,row in enumerate(raw):
 qi=unpack(row[:c.num_qubits]);mi=unpack(row[900:900+49140]);ph=unpack(row[-2:-1])[0];valid=unpack(row[-1:])[0]
 for seed in (37,217):
  s=km.Simulator(batch_size=n,seed=seed,debug_print=False,counting_operations=True);s.use_same_registers_as(c);s.write_across_shots(qs,qi);s.write_across_shots(pub,mi);s.do(c)
  qr=s.read_across_shots(qs);br=s.read_across_shots(bs);pe=s.read_phase_flipped_across_shots()!=ph;stats=s.operation_statistics()
  r=dict(panel=panel,seed=seed,shots=n,parent_regular=int(valid.sum()),restore_errors=int(np.any(qr[:840]!=qi[:840],axis=0).sum()),scratch_errors=int(np.any(qr[840:],axis=0).sum()),public_mask_errors=int(np.any(br[:49140]!=mi,axis=0).sum()),private_bit_errors=int(np.any(br[49140:],axis=0).sum()),phase_errors=int(pe.sum()),parent_regular_phase_errors=int((pe&valid).sum()),phase_error_indices=np.flatnonzero(pe).tolist(),total_paid=int(stats.num_toffoli_like),mean_paid=int(stats.num_toffoli_like)/n);res['panels'].append(r);out.write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(r),flush=True)
