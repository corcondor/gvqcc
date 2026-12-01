# SPDX-License-Identifier: Apache-2.0
"""Map surviving HMRs in the joint KMB to exact q36c parent op coordinates."""
from pathlib import Path
import sys, struct, numpy as np
def hmr_positions(path):
    path=Path(path)
    with path.open('rb') as f:
        h=struct.unpack('<16s4I9Q',f.read(104))
        assert h[1]==2 and h[2]==900
        while f.tell()<path.stat().st_size:
            sec,n=struct.unpack('<QQ',f.read(16))
            if sec==1:
                assert n==h[5]
                x=np.memmap(path,dtype=np.uint8,mode='r',offset=f.tell(),shape=(n,))
                return np.flatnonzero((x&127)==80).astype('<u8')
            f.seek(n,1)
    raise ValueError("missing opcode section")
a,b=map(hmr_positions,sys.argv[1:3])
kept=np.fromfile(sys.argv[3],dtype='<u8')
assert len(a)==len(b), "quotient must preserve HMR count"
j=np.searchsorted(b,kept)
assert np.all(j<len(b)) and np.array_equal(b[j],kept)
assert len(j)==len(np.unique(j))
out=a[j]
assert len(out)==len(hmr_positions(sys.argv[4]))
out.tofile(sys.argv[5])
print(f'HMR_PARENT {len(a)} INTERMEDIATE {len(b)} JOINT {len(out)} SAVED {len(a)-len(out)}')
