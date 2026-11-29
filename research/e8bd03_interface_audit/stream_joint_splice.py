"""Two-pass KMB splice with bounded RAM and compressed input/output support.

The public CLI accepts only the pinned adopted tape. It does not need an
expanded multi-GB input file. RESET/HMR instructions and scope boundaries must
survive each supplied replacement. This is a format/history guard, not a proof
of the replacement's value/phase contract or of the whole decoder.
"""
from contextlib import contextmanager
import argparse
import hashlib
import json
from pathlib import Path
import struct
import numpy as np
import zstandard as zstd

PIN='429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0'
MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
CHUNK=4*1024*1024

@contextmanager
def source(path):
    with Path(path).open('rb') as f:
        if str(path).endswith('.zst'):
            with zstd.ZstdDecompressor().stream_reader(f) as r:yield r
        else:yield f

class Reader:
    def __init__(self,f):self.f=f;self.sha=hashlib.sha256();self.bytes=0
    def read(self,n):
        b=self.f.read(n);self.sha.update(b);self.bytes+=len(b);return b
    def exact(self,n):
        out=bytearray()
        while len(out)<n:
            b=self.read(n-len(out))
            if not b:raise ValueError('truncated KMB')
            out.extend(b)
        return bytes(out)
    def transfer(self,n,out=None):
        while n:
            b=self.exact(min(n,CHUNK));n-=len(b)
            if out is not None:out(b)

def columns(gates):
    cols={t:bytearray() for t in range(1,10)}
    for op,a,b,t,bit,cond in gates:
        cols[1].append(op);arity=(op&48)>>4
        for tag,x in zip({0:(),1:(7,),2:(5,6),3:(2,3,4)}[arity],(a,b,t)):
            cols[tag].extend(struct.pack('<I',x))
        if op&64 and op&127 not in (6,7):cols[8].extend(struct.pack('<I',bit))
        if op&128:cols[9].extend(struct.pack('<I',cond))
    return {t:bytes(v) for t,v in cols.items()}

def decode(cols):
    values={t:iter(x[0] for x in struct.iter_unpack('<I',cols[t])) for t in range(2,10)}
    result=[]
    for op in cols[1]:
        arity=(op&48)>>4;a=b=t=bit=cond=0
        if arity==1:a=next(values[7])
        elif arity==2:a,b=next(values[5]),next(values[6])
        elif arity==3:a,b,t=next(values[2]),next(values[3]),next(values[4])
        if op&64 and op&127 not in (6,7):bit=next(values[8])
        if op&128:cond=next(values[9])
        result.append((op,a,b,t,bit,cond))
    assert all(next(it,None) is None for it in values.values())
    return result

def history(gates):
    # Equality of RNG sites alone is insufficient to prove phase equivalence.
    return [g for g in gates if g[0]&127 in (18,80)]

def scopes(gates):
    stack=[]
    for g in gates:
        if g[0]==129:stack.append(g[5])
        elif g[0]==1:
            if not stack:raise ValueError('replacement crosses an outer scope')
            stack.pop()
    if stack:raise ValueError('replacement leaves open scopes')

def load_patch(path):
    with Path(path).open(encoding='utf-8') as f:
        start,end,count,bits=map(int,next(f).split())
        gates=[tuple(map(int,line.split())) for line in f]
    assert len(gates)==count and start<end and all(len(g)==6 for g in gates)
    scopes(gates)
    for op,a,b,t,bit,cond in gates:
        assert 0<=op<255 and all(0<=x<900 for x in (a,b,t))
        if op&64 and op&127 not in (6,7):assert bit<bits
        if op&128:assert (cond&0x7fffffff)<bits
    return dict(name=Path(path).name,start=start,end=end,bits=bits,gates=gates,new=columns(gates),old={})

def load_program(path,cut,expected_raw):
    """Load an emitted classical-only program as a zero-length insertion."""
    with source(path) as f:
        r=Reader(f);header=r.exact(104)
        assert header[:16]==MAGIC
        version,q,b,nregs,*counts=struct.unpack_from('<4I9Q',header,16)
        assert (version,q,nregs)==(2,0,0) and counts[1:4]==[0,0,0]
        cols={}
        while raw:=r.read(16):
            tag,n=struct.unpack('<QQ',raw);assert tag not in cols and 1<=tag<=11
            cols[tag]=r.exact(n)
        assert r.sha.hexdigest()==expected_raw
    assert set(cols)==set(range(1,12)) and all(not cols[t] for t in range(2,8))
    ops=np.frombuffer(cols[1],dtype=np.uint8)
    assert np.isin(ops,[1,64,65,66,129,192,193,194]).all()
    scope_ops=ops[(ops==1)|(ops==129)]
    delta=np.where(scope_ops==129,1,-1).astype(np.int32).cumsum()
    assert not len(delta) or (delta.min()>=0 and delta[-1]==0)
    hist=np.bincount(ops,minlength=256).tolist();sizes=operand_counts(hist)
    assert len(cols[1])==counts[0] and len(cols[8])==4*sizes[8] and len(cols[9])==4*sizes[9]
    return dict(name=Path(path).name,start=cut,end=cut,bits=b,gates=None,rng_empty=True,
                new={t:cols[t] for t in range(1,10)},old={1:b''})

def operand_counts(hist):
    q1=q2=q3=bc=cc=0
    for op,n in enumerate(hist):
        arity=(op&48)>>4
        q1+=n*(arity==1);q2+=n*(arity==2);q3+=n*(arity==3)
        bc+=n*bool(op&64 and op&127 not in (6,7));cc+=n*bool(op&128)
    return {2:q3,3:q3,4:q3,5:q2,6:q2,7:q1,8:bc,9:cc}

def inspect(path,patches,expected):
    with source(path) as stream:
        r=Reader(stream);header=r.exact(104)
        assert header[:16]==MAGIC
        version,q,b,nregs,*counts=struct.unpack_from('<4I9Q',header,16)
        assert version==2 and q==900
        assert patches[-1]['end']<=counts[0]
        markers=sorted({0,counts[0],*[p[k] for p in patches for k in ('start','end')]})
        hist=[0]*256;prefix={};lengths={};registers=0
        while raw:=r.read(16):
            assert len(raw)==16
            tag,n=struct.unpack('<QQ',raw)
            if tag==0:
                registers+=1;r.transfer(n);continue
            assert 1<=tag<=11 and tag not in lengths;lengths[tag]=n
            if tag==1:
                assert n==counts[0]
                for lo,hi in zip(markers,markers[1:]):
                    prefix[lo]=operand_counts(hist)
                    patch=next((p for p in patches if p['start']==lo and p['end']==hi),None)
                    saved=bytearray();left=hi-lo
                    while left:
                        data=r.exact(min(CHUNK,left));left-=len(data)
                        if patch is not None:saved.extend(data)
                        local=np.bincount(np.frombuffer(data,dtype=np.uint8),minlength=256)
                        hist=[int(a)+int(b) for a,b in zip(hist,local)]
                    if patch is not None:patch['old'][1]=bytes(saved)
                prefix[counts[0]]=operand_counts(hist)
                for p in patches:
                    p['lo']={1:p['start'],**{t:4*prefix[p['start']][t] for t in range(2,10)}}
                    p['hi']={1:p['end'],**{t:4*prefix[p['end']][t] for t in range(2,10)}}
            elif 2<=tag<=9:
                assert 1 in lengths
                at=0
                for p in patches:
                    r.transfer(p['lo'][tag]-at)
                    p['old'][tag]=r.exact(p['hi'][tag]-p['lo'][tag]);at=p['hi'][tag]
                r.transfer(n-at)
            else:r.transfer(n)
        assert registers==nregs and set(lengths)==set(range(1,12))
        for tag in range(2,10):assert lengths[tag]==4*prefix[counts[0]][tag]
        assert r.sha.hexdigest()==expected,('wrong baseline',r.sha.hexdigest())
    for p in patches:
        old=decode(p['old']);scopes(old)
        replacement_history=[] if p.get('rng_empty') else history(p['gates'])
        if history(old)!=replacement_history:raise ValueError('RESET/HMR history differs: '+p['name'])
    return header,lengths,hist

def splice(input_path,output_path,patches,expected=PIN):
    patches=sorted(patches,key=lambda p:p['start'])
    assert patches and all(a['end']<=b['start'] for a,b in zip(patches,patches[1:]))
    target=Path(output_path);assert not target.exists(), 'refusing overwrite'
    partial=target.with_name(target.name+'.partial');assert not partial.exists()
    header,lengths,hist=inspect(input_path,patches,expected)
    version,q,b,nregs,*counts=struct.unpack_from('<4I9Q',header,16)
    b=max(b,*[p['bits'] for p in patches])
    for j,tag in enumerate((1,2,5,7,8,9)):
        size=1 if tag==1 else 4
        counts[j]+=sum((len(p['new'][tag])-len(p['old'][tag]))//size for p in patches)
    newhead=MAGIC+struct.pack('<4I9Q',version,q,b,nregs,*counts)
    outsha=hashlib.sha256();written=0
    with partial.open('wb') as raw:
        sink=zstd.ZstdCompressor(level=3).stream_writer(raw,closefd=False) if str(target).endswith('.zst') else raw
        def put(data):
            nonlocal written
            outsha.update(data);written+=len(data);sink.write(data)
        with source(input_path) as stream:
            r=Reader(stream);assert r.exact(104)==header;put(newhead)
            while data:=r.read(16):
                tag,n=struct.unpack('<QQ',data)
                if not 1<=tag<=9:put(data);r.transfer(n,put);continue
                length=n+sum(len(p['new'][tag])-len(p['old'][tag]) for p in patches)
                put(struct.pack('<QQ',tag,length));at=0
                for p in patches:
                    r.transfer(p['lo'][tag]-at,put)
                    r.transfer(p['hi'][tag]-p['lo'][tag]);put(p['new'][tag]);at=p['hi'][tag]
                r.transfer(n-at,put)
            assert r.sha.hexdigest()==expected,'input changed between passes'
        if sink is not raw:sink.close()
    partial.rename(target)
    newhist=hist.copy()
    for p in patches:
        for op in p['old'][1]:newhist[op]-=1
        for op in p['new'][1]:newhist[op]+=1
    return dict(input_raw_sha256=expected,output_raw_sha256=outsha.hexdigest(),
        output_raw_bytes=written,qubits=q,bits=b,instructions=counts[0],static_paid=counts[1],
        before_ccx=hist[49]+hist[177],after_ccx=newhist[49]+newhist[177],
        before_ccz=hist[48]+hist[176],after_ccz=newhist[48]+newhist[176],
        patches=[p['name'] for p in patches],history_preserved=True,
        whole_value_phase_verified=False,official_score_claimed=False)

def main():
    p=argparse.ArgumentParser();p.add_argument('adopted');p.add_argument('output')
    p.add_argument('patches',nargs='+');a=p.parse_args()
    result=splice(a.adopted,a.output,[load_patch(x) for x in a.patches])
    Path(a.output+'.receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
