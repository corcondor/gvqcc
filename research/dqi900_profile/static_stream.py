"""Read the complete compressed KMB without creating a multi-GB raw copy."""
from pathlib import Path
import hashlib,json,struct,sys,zstandard
import numpy as np

def main():
    path=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
    digest=hashlib.sha256();bins=[];total=np.zeros(256,dtype=np.int64);registers=0
    with path.open('rb') as f,zstandard.ZstdDecompressor().stream_reader(f) as src:
        def read(n):
            b=src.read(n);assert len(b)==n,(len(b),n);digest.update(b);return b
        head=read(104);version,Q,B,R,*counts=struct.unpack_from('<4I9Q',head,16);assert version==2
        while True:
            block=src.read(16)
            if not block:break
            assert len(block)==16;digest.update(block);tag,n=struct.unpack('<QQ',block)
            if tag==0:registers+=1
            if tag==1:
                assert n==counts[0]
                for lo in range(0,n,1000000):
                    hi=min(n,lo+1000000);a=np.frombuffer(read(hi-lo),dtype=np.uint8);c=np.bincount(a,minlength=256);total+=c
                    row=dict(start=lo,end=hi,paid=int(c[48]+c[49]+c[50]+c[176]+c[177]+c[178]),
                        CCX=int(c[49]+c[177]),CCZ=int(c[48]+c[176]),CSWAP=int(c[50]+c[178]),HMR=int(c[80]+c[208]),CX=int(c[33]+c[161]),
                        classical=int(sum(c[i]+c[i+128] for i in [64,65,66])),conditioned_paid=int(c[176]+c[177]+c[178]))
                    bins.append(row)
            else:
                while n:
                    k=min(n,4<<20);read(k);n-=k
    assert registers==R
    paid=sum(x['paid'] for x in bins);assert paid==counts[1]
    result=dict(raw_sha256=digest.hexdigest(),qubits=Q,bits=B,operations=counts[0],static_paid=paid,
        CCX=sum(x['CCX'] for x in bins),CCZ=sum(x['CCZ'] for x in bins),CSWAP=sum(x['CSWAP'] for x in bins),
        opcode_counts={str(i):int(c) for i,c in enumerate(total) if c},bins=bins)
    assert result['raw_sha256']=='233ab1f8696576cc77e1d5cf56e1a78ac491cb8250c364c65bf45ef48a1be432'
    (out/'static_profile.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(operations=result['operations'],paid=paid,top_bins=sorted(bins,key=lambda x:x['paid'],reverse=True)[:12])),flush=True)

if __name__=='__main__':main()
