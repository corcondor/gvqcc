"""Authenticate and frame the entire physical D35 segment within the latest 4f9ac93c complete circuit."""
from contextlib import ExitStack
import argparse, hashlib, json, os, struct, tempfile
from pathlib import Path
import numpy as np
import zstandard
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from rebuild_reversed_donor import frame_planes

SLOTS=(0,1,1,1,2,2,3,4,5)
def reader(stack,path):
    f=stack.enter_context(path.open('rb'))
    return stack.enter_context(zstandard.ZstdDecompressor().stream_reader(f,read_across_frames=True)) if path.suffix=='.zst' else f

def read_exact(s,n,h=None):
    data=s.read(n)
    if len(data)!=n:raise EOFError((n,len(data)))
    if h is not None:h.update(data)
    return data

def chunks(s,n,h=None):
    for i in range(0,n,1<<20):
        yield read_exact(s,min(n-i,1<<20),h)

def offsets(path,sites):
    out=[]
    with ExitStack() as st:
        s=reader(st,path); read_exact(s,104); t,n=struct.unpack('<QQ',read_exact(s,16))
        while t==0:
            read_exact(s,n);t,n=struct.unpack('<QQ',read_exact(s,16))
        if t!=1:raise ValueError('opcode plane missing')
        hist=np.zeros(256,dtype='i8');ops=np.arange(256);last=0
        for pc in sites:
            if not(last<=pc<=n):raise ValueError('bad span')
            for block in chunks(s,pc-last):hist+=np.bincount(np.frombuffer(block,'u1'),minlength=256)
            out.append(np.array([pc,*[hist[((ops>>4)&3)==k].sum() for k in (3,2,1)],hist[(ops&64)!=0].sum(),hist[(ops&128)!=0].sum(),0,0,0],dtype='i8'))
            last=pc
    return out

PARENT='4f9ac93cede867f5d08be4a245b5293bce9cf9291884832b6bcdccba31ca9162'
DONOR='9415432cf7bec6a2da8f4b734dce2f73cac6993391055df41c4d0fe6b66c4e15'
START=209389504
BANK=320570
PUBLIC=49140

def promote(source,donor,dest):
    gates=frame_planes()
    planes={tag:gates.get(tag,b'') for tag in range(1,10)}
    delta=np.array([len(planes[i])//(1 if i==1 else 4) for i in (1,2,5,7,8,9)]+[0,0,0],dtype='i8')
    with ExitStack() as stack:
        a=reader(stack,source);d=reader(stack,donor)
        hp,hd,out=(hashlib.sha256() for _ in range(3))
        h=read_exact(a,104,hp);dh=read_exact(d,104,hd)
        if struct.unpack_from('<4I',h,16)!=(2,889,356809,4165):raise ValueError('parent ABI')
        donor_bits=struct.unpack_from('<I',dh,24)[0]
        if struct.unpack_from('<4I',dh,16)!=(2,889,donor_bits,4165) or donor_bits-PUBLIC!=356809-BANK:
            raise ValueError('donor ABI')
        pc=np.array(struct.unpack_from('<9Q',h,32),dtype='i8')
        dc=np.array(struct.unpack_from('<9Q',dh,32),dtype='i8')
        end=START+int(dc[0]-2*delta[0])
        left,right=offsets(source,(START,end))
        if not np.array_equal(right-left,dc-2*delta):raise ValueError('donor plane lengths')
        tmp=stack.enter_context(tempfile.NamedTemporaryFile(dir=dest.parent))
        proof={};meta=hashlib.sha256()
        with zstandard.ZstdCompressor(level=2).stream_writer(tmp,closefd=False) as w:
            def put(b):w.write(b);out.update(b)
            put(h[:32]+struct.pack('<9Q',*(pc+2*delta)))
            while True:
                tag,n=struct.unpack('<QQ',read_exact(a,16,hp));dt,dn=struct.unpack('<QQ',read_exact(d,16,hd))
                if tag!=dt or not 0<=tag<=11:raise ValueError('section order')
                if tag in (0,10,11):
                    av=read_exact(a,n,hp);dv=read_exact(d,dn,hd)
                    if av!=dv:raise ValueError('public register map mismatch')
                    rec=struct.pack('<QQ',tag,n)+av;meta.update(rec);put(rec)
                    if tag==11:break
                    continue
                unit=1 if tag==1 else 4; ix=SLOTS[tag-1]
                lo,hi=(int(v[ix])*unit for v in (left,right))
                f=planes[tag]
                if dn!=hi-lo+2*len(f):raise ValueError('mapped span length')
                put(struct.pack('<QQ',tag,n+2*len(f)))
                pref=hashlib.sha256();suf=hashlib.sha256()
                for b in chunks(a,lo,hp):pref.update(b);put(b)
                if read_exact(d,len(f),hd)!=f:raise ValueError('first frame')
                put(f)
                for b in chunks(a,hi-lo,hp):
                    db=read_exact(d,len(b),hd)
                    if tag in (8,9):
                        v=np.frombuffer(db,'<u4');idx=v&0x7fffffff
                        if np.any(idx>=donor_bits):raise ValueError('bit range')
                        db=((v&0x80000000)|np.where(idx<PUBLIC,idx,idx+BANK-PUBLIC)).astype('<u4').tobytes()
                    if db!=b:raise ValueError('mapped original differs on plane '+str(tag))
                    put(b)
                if read_exact(d,len(f),hd)!=f:raise ValueError('last frame')
                put(f)
                for b in chunks(a,n-hi,hp):suf.update(b);put(b)
                proof[tag]=dict(original_donor_bytes=hi-lo,prefix_sha256=pref.hexdigest(),suffix_sha256=suf.hexdigest())
            if a.read(1) or d.read(1) or hp.hexdigest()!=PARENT or hd.hexdigest()!=DONOR:
                raise ValueError('input identities')
        tmp.flush();os.link(tmp.name,dest)
    return dict(parent=PARENT,framed_donor=DONOR,sha256=out.hexdigest(),num_qubits=889,added_classical_bits=0,
            added_static_paid=0,instructions=int(pc[0]+2*delta[0]),added_instructions=int(2*delta[0]),
            original_interval=[START,end],new_interval=[START,end+2*int(delta[0])],public_abi_sha256=meta.hexdigest(),preserved=proof)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('parent','donor','destination','receipt'):p.add_argument(key,type=Path)
    a=p.parse_args();r=promote(a.parent,a.donor,a.destination);a.receipt.write_text(json.dumps(r,indent=2)+'\n')
