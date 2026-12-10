#!/usr/bin/env python3
import numpy as np
from pathlib import Path
P=624309
def stats(prefix,n):
    a=np.zeros(P,np.int64);h=np.zeros(P,np.int64)
    for i in range(n):
        d=np.fromfile(f'{prefix}-{i}.stats',dtype='<u2')
        assert len(d)==2*P
        a+=d[:P];h+=d[P:]
    return a,h
a,h=stats('train',8)
b,j=stats('cal',8)
s=(a>=1024)&(h==0)&(b>=1024)&(j==0)
assert s.sum()==1383
Path('candidate_selection.bin').write_bytes(s.astype(np.uint8).tobytes())
c,k=stats('test-parent',16)
s &= (c>=2048)&(k==0)
assert s.sum()==1276
Path('candidate_selection_v2.bin').write_bytes(s.astype(np.uint8).tobytes())
