"""Optional Native KickMix replay. Requires competition KickMix 1.0.0 runtime.
Executed for both tapes in this experiment. Does not submit or run official verifier.
"""
import sys,struct,json
import numpy as np
import kickmix as km
from pathlib import Path
path,fixture=map(Path,sys.argv[1:3]);
with path.open('rb') as f:
 f.read(16);v,Q,B,n=struct.unpack('<IIII',f.read(16))
assert v==2 and Q in (884,896,900)
raw=np.fromfile(fixture,dtype='<u8').reshape(2,Q+B+2)
shots=64
unpack=lambda x:((x[:,None]>>np.arange(shots,dtype=np.uint64))&1).astype(bool)
c=km.Circuit.from_file(str(path));qs=km.array([km.q(i) for i in range(Q)]);bs=km.array([km.b(i) for i in range(B)])
for panel,row in enumerate(raw):
 for seed in (37,217):
  s=km.Simulator(batch_size=shots,seed=seed,debug_print=False,counting_operations=True)
  s.use_same_registers_as(c);s.write_across_shots(qs,unpack(row[:Q]));s.write_across_shots(bs,unpack(row[Q:Q+B]));s.do(c)
  qr=s.read_across_shots(qs);br=s.read_across_shots(bs);p=s.read_phase_flipped_across_shots();target=unpack(row[-2:-1])[0];valid=unpack(row[-1:])[0]
  print(json.dumps(dict(panel=panel,seed=seed,shots=shots,restore_errors=int(np.any(qr[:840]!=unpack(row[:840]),axis=0).sum()),scratch_errors=int(np.any(qr[840:],axis=0).sum()),public_mask_errors=int(np.any(br[:49140]!=unpack(row[Q:Q+49140]),axis=0).sum()),private_errors=int(np.any(br[49140:]!=unpack(row[Q+49140:Q+B]),axis=0).sum()),mean_paid=float(s.operation_statistics().num_toffoli_like)/shots,hmr=int(s.operation_statistics().get("HMR",0))/shots,phase_errors=int((p!=target).sum()),regular_chart_phase_errors=int(((p!=target)&valid).sum()))),flush=True)
