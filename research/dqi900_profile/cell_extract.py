"""Extract exact physical operands around the first 11-paid cell, streaming.

The opcode-pattern detector does not establish a semantic stage boundary.
This audit retains surrounding scope and HMR operations for separate review.
"""
import hashlib,json,struct,sys
from pathlib import Path
import numpy as np
import zstandard

def main():
    source,out=map(Path,sys.argv[1:]);lo=465217485-2048;hi=465217485+4096
    before=np.zeros(256,dtype=np.int64);selected=None;columns={};digest=hashlib.sha256()
    with source.open('rb') as f,zstandard.ZstdDecompressor().stream_reader(f) as src:
        def read(n):
            b=src.read(n);assert len(b)==n;digest.update(b);return b
        def skip(n):
            while n:
                k=min(n,4<<20);read(k);n-=k
        header=read(104)
        while True:
            h=src.read(16)
            if not h:break
            digest.update(h);tag,n=struct.unpack('<QQ',h)
            if tag==1:
                for start in range(0,lo,1000000):
                    a=np.frombuffer(read(min(1000000,lo-start)),dtype=np.uint8)
                    before+=np.bincount(a,minlength=256)
                selected=np.frombuffer(read(hi-lo),dtype=np.uint8).copy();skip(n-hi)
            elif 2<=tag<=9:
                assert selected is not None
                def uses(op):
                    arity=(op&48)>>4;base=op&127
                    return (arity==3 if tag in (2,3,4) else arity==2 if tag in (5,6) else arity==1 if tag==7 else bool(op&64) and base not in (6,7) if tag==8 else bool(op&128))
                offset=sum(int(c) for op,c in enumerate(before) if uses(op))*4
                count=sum(uses(int(op)) for op in selected);skip(offset)
                columns[tag]=iter(struct.unpack('<'+'I'*count,read(4*count)))
                skip(n-offset-4*count)
            else:skip(n)
    sha=digest.hexdigest();assert sha=='233ab1f8696576cc77e1d5cf56e1a78ac491cb8250c364c65bf45ef48a1be432'
    gates=[]
    for i,opcode in enumerate(selected):
        op=int(opcode);g=dict(index=lo+i,opcode=op);arity=(op&48)>>4;base=op&127
        for tag,key in ({2:'a',3:'b',4:'t'} if arity==3 else {5:'a',6:'b'} if arity==2 else {7:'a'} if arity==1 else {}).items():g[key]=next(columns[tag])
        if op&64 and base not in (6,7):g['bit']=next(columns[8])
        if op&128:g['cond']=next(columns[9])
        gates.append(g)
    result=dict(raw_sha256=sha,start=lo,end=hi,scope='Physical context only; boundaries are not certified replacement boundaries.',gates=gates)
    out.write_text(json.dumps(result,indent=2)+'\n')
    paid=[g for g in gates if (g['opcode']&127) in (48,49,50)]
    print(json.dumps(dict(raw_sha256=sha,paid_near_first_cell=[g for g in paid if g['index']>=465217485][:24]),indent=2))

if __name__=='__main__':main()
