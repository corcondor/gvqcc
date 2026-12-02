# SPDX-License-Identifier: Apache-2.0
"""Compose the new exact retirement HMR map with the #600 donor map."""
import sys,struct
from pathlib import Path
import numpy as np
def positions(path):
    p=Path(path)
    with p.open("rb") as f:
        h=struct.unpack("<16s4I9Q",f.read(104))
        assert h[1]==2 and h[2]==900
        while f.tell()<p.stat().st_size:
            sec,n=struct.unpack("<QQ",f.read(16))
            if sec==1:
                assert n==h[5]
                x=np.memmap(p,dtype=np.uint8,mode="r",offset=f.tell(),shape=(n,))
                return np.flatnonzero((x&127)==80).astype("<u8")
            f.seek(n,1)
    raise ValueError("missing opcode section")
a,b,midmap,retmap,out=sys.argv[1:]
parent=positions(a);child=positions(b)
keys=np.fromfile(midmap,dtype="<u8")
kept=np.fromfile(retmap,dtype="<u8")
assert len(parent)==len(keys)==len(np.unique(keys))
idx=np.searchsorted(parent,kept)
assert np.all(idx<len(parent)) and np.array_equal(parent[idx],kept)
assert len(kept)==len(child)==len(np.unique(kept))
keys[idx].astype("<u8").tofile(out)
print("COMPOSED_HMR",len(parent),len(child),"SAVED",len(parent)-len(child))
