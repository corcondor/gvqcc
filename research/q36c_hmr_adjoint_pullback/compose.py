# SPDX-License-Identifier: Apache-2.0
"""Compose moved HMR order with the original q36c coordinate map."""
import sys
from pathlib import Path
import struct
import numpy as np
def positions(path):
    p=Path(path)
    with p.open('rb') as f:
        h=struct.unpack('<16s4I9Q',f.read(104))
        assert h[1]==2 and h[2]==900
        while f.tell()<p.stat().st_size:
            sec,n=struct.unpack('<QQ',f.read(16))
            if sec==1:
                assert n==h[5]
                v=np.memmap(p,dtype=np.uint8,mode='r',offset=f.tell(),shape=(n,))
                return np.flatnonzero((v&127)==80).astype('<u8')
            f.seek(n,1)
    raise ValueError('missing opcode section')
parent,mid,retire_map,pullback_map,final,out=sys.argv[1:]
a,b,c=map(positions,[parent,mid,final])
r=np.fromfile(retire_map,dtype='<u8')
m=np.fromfile(pullback_map,dtype='<u8')
assert len(b)==len(c)==len(r)==len(m)
assert np.array_equal(np.sort(m),b)
idx=np.searchsorted(b,m)
assert np.all(idx<len(b)) and np.array_equal(b[idx],m)
assert len(np.unique(r))==len(r)
assert np.all(np.isin(r,a))
r[idx].tofile(out)
print(f'HMR_PARENT {len(a)} INTERMEDIATE {len(b)} FINAL {len(c)} SAVED {len(a)-len(c)}')
