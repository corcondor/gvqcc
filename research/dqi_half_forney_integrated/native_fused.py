import sys,struct
import numpy as np
import kickmix as km
from pathlib import Path
path=Path(sys.argv[1]); fixture=Path(sys.argv[2])
with path.open('rb') as f:
    f.read(16);v,Q,B,n=struct.unpack('<IIII',f.read(16))
assert v==2 and Q==888
a=np.fromfile(fixture,dtype='<u8')
assert len(a)==Q+B+1
n=64
def unpack(x):return ((x[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(bool)
q=km.array([km.q(i) for i in range(Q)])
b=km.array([km.b(i) for i in range(B)])
c=km.Circuit.from_file(str(path))
assert c.num_qubits==Q
for seed in (37,217):
    s=km.Simulator(batch_size=n,seed=seed,debug_print=False,counting_operations=True)
    s.use_same_registers_as(c)
    s.write_across_shots(q,unpack(a[:Q]))
    s.write_across_shots(b,unpack(a[Q:Q+B]))
    s.do(c)
    assert np.array_equal(s.read_across_shots(q),unpack(a[:Q]))
    assert np.array_equal(s.read_across_shots(b)[:49140],unpack(a[Q:Q+49140]))
    assert not np.any(s.read_across_shots(b)[49140:])
    assert np.array_equal(s.read_phase_flipped_across_shots(),unpack(a[-1:])[0])
    print('Native KickMix full fixed-profile P,N phase stage 64 shots PASS seed',seed,flush=True)
