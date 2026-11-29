"""Locate in-tape classical use of public mask bits, without assuming it is the root scan."""
import json,mmap,sys
import numpy as np
from full_check import header

def audit(inputs):
    with open(inputs,'rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm:
        q,b,named,regs,ps=header(mm)
        ops=np.frombuffer(mm,np.uint8,ps[1][1],ps[1][0])
        ids=np.array([x for i in range(4095) for x in named['E'+str(i)]],dtype=np.int32)
        flags=np.full(b,-1,dtype=np.int32);flags[ids]=np.arange(len(ids))
        windows={}
        for col,flag in ((8,64),(9,128)):
            shift=0
            flat=np.frombuffer(mm,'<u4',ps[col][1]//4,ps[col][0])
            for start in range(0,len(ops),2_000_000):
                o=ops[start:start+2_000_000]
                selected=np.flatnonzero(o&flag)
                row=flat[shift:shift+len(selected)]
                shift+=len(selected)
                # Tagged q operands (if any) are not classical IDs.
                mask=row<b
                fg=np.full(row.shape,-1,dtype=np.int32);fg[mask]=flags[row[mask]]
                if not (fg>=0).any():continue
                hit=selected[fg>=0]; z=fg[fg>=0]
                js=windows.setdefault(col,[])
                js.append(dict(first=int(hit[0]+start),last=int(hit[-1]+start),count=len(hit),
                               unique=int(np.unique(z).size),min_mask=int(z.min()),max_mask=int(z.max()),
                               ops={str(i):int(np.count_nonzero(o[hit]==i)) for i in np.unique(o[hit])}))
            assert shift==len(flat)
            del flat, row, o
        del ops
    return windows
if __name__=='__main__':
    print(json.dumps(audit(sys.argv[1]),indent=2))
