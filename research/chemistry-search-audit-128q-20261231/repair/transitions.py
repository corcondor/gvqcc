"""Compare the original KMB data paths on all affected forward and backward rows."""
from pathlib import Path
import json,sys
import numpy as np
import struct

# Data-path reader adapted from the Bank 11 audit.
def ops(path):
    # Only data-path operations are returned. 128, 144, 160 are phase terms.
    d = Path(path).read_bytes()
    version,count=struct.unpack_from('<2I',d,16)
    assert version==2 and 46<=count<=128
    pos = 104
    col = {}
    while pos < len(d):
        key, size = struct.unpack_from('<2Q', d, pos)
        pos += 16
        if 1 <= key <= 9:
            data = d[pos:pos+size]
            col[key] = data if key == 1 else iter(x[0] for x in struct.iter_unpack('<I', data))
        pos += size
    assert pos == len(d)
    assert len(col[1]) == struct.unpack_from('<Q', d, 32)[0]
    for code in col[1]:
        assert code in (17, 33, 49, 80, 128, 144, 160)
        columns = ((), (7,), (5, 6), (2, 3, 4))[(code >> 4) & 3]
        wires = [next(col[k]) for k in columns]
        if code & 64:
            next(col[8])
        if code & 128:
            next(col[9])
        if code < 128:
            yield {17:'X', 33:'CX', 49:'CCX', 80:'HMR'}[code], wires
    assert all(next(col[k], None) is None for k in range(2, 10))


def stream(words):
    B=words.reshape(-1,15,5)
    return np.concatenate([np.zeros_like(B[:,:1]),B],axis=1)

def check(folder,records):
    original=np.load(folder/'submission.npz')['angle_words']
    versions=[stream(original)]
    for r in records:
        w=original.copy()
        for addr,col,step in r['changes']:w[addr,col]=(w[addr,col]+step)%128
        versions.append(stream(w))
    failed=[set() for v in versions]
    addresses=sorted({t[0] for r in records for t in r['changes']})
    for k in range(15):
        tests=[(i,a,v[a,k+d],v[a,k+1-d]) for i,v in enumerate(versions) for a in addresses for d in (0,1)]
        def encode(a,x):
            return int(a)+sum(int(b)<<(11+7*j) for j,b in enumerate(x))
        inputs=[encode(a,x) for i,a,x,y in tests]
        outputs=[encode(a,y) for i,a,x,y in tests]
        q=[sum(((w>>b)&1)<<j for j,w in enumerate(inputs)) for b in range(128)]
        for op,args in ops(folder/f'angle_k_{k}.kmb'):
            i=args[0]
            if op=='X':q[i]^=(1<<len(tests))-1
            if op=='CX':q[args[1]]^=q[i]
            if op=='CCX':q[args[2]]^=q[i]&q[args[1]]
            if op=='HMR':q[i]=0
        for j,(i,a,x,y) in enumerate(tests):
            if outputs[j]!=sum(((v>>j)&1)<<b for b,v in enumerate(q)):failed[i].add(k)
    assert not failed[0]
    return [dict(last_change=r['changes'][-1],failed_banks=sorted(s)) for r,s in zip(records,failed[1:])]

if __name__=='__main__':
    print(json.dumps(check(Path(sys.argv[1]),json.loads(Path(sys.argv[2]).read_text())['records']),indent=2))

