"""Build authenticated 889Q complete KMBs from 61c77130 or 4f9ac93c."""
import argparse
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import struct
import tempfile

import numpy as np
import zstandard
from coordinate_frame import frame_planes

P61 = '61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85'
P4F = '4f9ac93cede867f5d08be4a245b5293bce9cf9291884832b6bcdccba31ca9162'
PARENTS = {P61: (320570,213763047),P4F:(356809,268708651)}
VARIANTS = {
 '47ccab249282521ff05dff9ca781e8cc4deb909dca51ebb025c78378f62ea96e':'3123840deddb3dbdbca2a328dcc93986346c9ac28168ac5003d2c1f5ef64dc97',
 'ffcea9625cfa8106a1ff2f4d3e4766df7b0a4a4f7c3dc5b2666a3268dd51cacc':'d81a7424b891c307f7656ca98d1f071f93e537ac4f9a3db7b757526266ee42d4',
 '897879ff1693d17ebe75da243bc9c29d5f0ce4a1eb53610e38b5092cb3558e34':'91838a366180e8dc4e94c659347460e5b1449ae6f09bcdda9b808082e601fbeb',
}
DENSE_DONOR='d5ede4446f77330ee5306a26193a44b2dc65662d7234126e2ab2b16a32aceca9'
DENSE_REMOVALS=((119081762,160349631),(160349632,160349633),(202959793,202959794))
SHORT=209389504
PUBLIC=49140
BANK=320570
SLOTS=(0,1,1,1,2,2,3,4,5)
BLOCK=1<<19
def read(f,n):
    data=f.read(n)
    if len(data)!=n:raise EOFError(n)
    return data
def chunks(f,n):
    for i in range(0,n,BLOCK):
        yield read(f,min(BLOCK,n-i))
def counts_at(path,sites):
    codes=np.arange(256);hist=np.zeros(256,dtype='i8');last=0;res={}
    with zstandard.open(path,'rb') as f:
        read(f,104)
        while True:
            t,n=struct.unpack('<QQ',read(f,16))
            if t==1:break
            for _ in chunks(f,n):pass
        for pc in sorted(set(sites)):
            if not last<=pc<=n:raise ValueError('invalid opcode position')
            for buf in chunks(f,pc-last):hist+=np.bincount(np.frombuffer(buf,'u1'),minlength=256)
            res[pc]=np.array([pc,*[hist[((codes>>4)&3)==k].sum() for k in (3,2,1)],hist[(codes&64)!=0].sum(),hist[(codes&128)!=0].sum(),0,0,0],dtype='i8')
            last=pc
    return res
def build(parent,parent_hash,donor,donor_hash,dest):
    if dest.exists():raise FileExistsError(dest)
    old_bits,short_end=PARENTS[parent_hash]
    intervals=(*DENSE_REMOVALS,(SHORT,short_end))
    offsets=counts_at(parent,[p for span in intervals for p in span])
    removed=sum(offsets[z]-offsets[a] for a,z in intervals)
    frame=frame_planes()
    per_frame=np.array([len(frame.get(t,b''))//(1 if t==1 else 4) for t in (1,2,5,7,8,9)]+[0,0,0])
    with ExitStack() as st:
        source=st.enter_context(zstandard.open(parent,'rb'));operand=st.enter_context(zstandard.open(donor,'rb'))
        input_hash,operand_hash,out_hash=[hashlib.sha256() for _ in range(3)]
        def take(f,h,n):
            buf=read(f,n);h.update(buf);return buf
        h=take(source,input_hash,104);dh=take(operand,operand_hash,104)
        if struct.unpack_from('<4I',h,16)!=(2,889,old_bits,4165):raise ValueError('parent register mapping')
        dv,dq,db,dr=struct.unpack_from('<4I',dh,16)
        if (dv,dq,dr)!=(2,889,4165) or db<=PUBLIC:raise ValueError('donor register mapping')
        scratch=db-PUBLIC;out_bits=BANK+scratch
        nums=np.array(struct.unpack_from('<9Q',h,32),dtype='i8')-removed+2*per_frame+np.array(struct.unpack_from('<9Q',dh,32),dtype='i8')
        nums[0]+=scratch;nums[4]+=scratch
        tmp=st.enter_context(tempfile.NamedTemporaryFile(dir=dest.parent))
        with zstandard.ZstdCompressor(level=2).stream_writer(tmp,closefd=False) as output:
            def emit(buf):
                output.write(buf);out_hash.update(buf)
            def copy(n,keep=True):
                for buf in chunks(source,n):
                    input_hash.update(buf)
                    if keep:emit(buf)
            emit(h[:24]+struct.pack('<I',out_bits)+h[28:32]+struct.pack('<9Q',*nums))
            while True:
                tag,n=struct.unpack('<QQ',take(source,input_hash,16));t,m=struct.unpack('<QQ',take(operand,operand_hash,16))
                if tag!=t:raise ValueError('section tags')
                if 1<=tag<=9:
                    slot=SLOTS[tag-1];unit=1 if tag==1 else 4;last=0
                    emit(struct.pack('<QQ',tag,int(nums[slot])*unit))
                    for a,z in intervals:
                        lo,hi=(int(offsets[site][slot])*unit for site in (a,z));copy(lo-last);copy(hi-lo,False);last=hi
                    prefix=frame.get(tag,b'')
                    emit(prefix)
                    for buf in chunks(operand,m):
                        operand_hash.update(buf)
                        if tag in (8,9):
                            words=np.frombuffer(buf,'<u4');index=words&0x7fffffff
                            if np.any(index>=db):raise ValueError('classical address')
                            buf=((words&0x80000000)|np.where(index<PUBLIC,index,index+BANK-PUBLIC)).astype('<u4').tobytes()
                        emit(buf)
                    emit(prefix)
                    if tag==1:emit(bytes([64])*scratch)
                    if tag==8:emit(np.arange(BANK,out_bits,dtype='<u4').tobytes())
                    copy(n-last)
                else:
                    left=take(source,input_hash,n);right=take(operand,operand_hash,m)
                    if left!=right:raise ValueError('public ABI mismatch')
                    emit(struct.pack('<QQ',tag,n));emit(left)
                if tag==11:break
            if source.read(1) or operand.read(1):raise ValueError('trailing bytes')
            identity=out_hash.hexdigest()
            if (input_hash.hexdigest(),operand_hash.hexdigest(),identity)!=(parent_hash,donor_hash,VARIANTS[donor_hash]):
                raise ValueError(('identity mismatch',input_hash.hexdigest(),operand_hash.hexdigest(),identity))
        tmp.flush();os.link(tmp.name,dest)
    return dict(parent=parent_hash,short_donor=donor_hash,dense_donor=DENSE_DONOR,sha256=identity,qubits=889,bits=out_bits,operations=int(nums[0]))
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('parent',type=Path);a.add_argument('donor',type=Path);a.add_argument('output',type=Path);a.add_argument('--parent-sha',choices=PARENTS,required=True);a.add_argument('--donor-sha',choices=VARIANTS,required=True);a.add_argument('--receipt',type=Path)
    v=a.parse_args();result=build(v.parent,v.parent_sha,v.donor,v.donor_sha,v.output)
    saved=json.dumps(result,indent=2)+'\n'
    if v.receipt:v.receipt.write_text(saved)
    print(saved,end='')
