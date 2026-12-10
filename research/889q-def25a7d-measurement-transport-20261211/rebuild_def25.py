"""Rebuild and authenticate the already-reported, NOT ADOPTED def25a7d."""
import argparse, hashlib, os, struct
from pathlib import Path
import numpy as np
import zstandard as zstd
PARENT="4e7b92e7e19cd8d2c64481462dbfd917a857f0d02f13955b32ecd7f9b0dc6831"
RESULT="def25a7d4151738846b8aeacdb1adc38e45a93cc7567f29286af9a3f62f058cd"
HMR_PCS=(114583842,114586199,114586255,114587146,114599502,114599558,114601444,114603388,114605332,114607276,114609220,114611164,114631725,114631812,115162401,115162468,115162499,115828140,115828585,115828652,115828750,116467560,116468005,116468072,116468103,116468170,116468228,116468439,116468566,116468624,117040705,117040736,117596359,117596804,117596871,117596902,117596969,117597027,117597238,117597365,117597423,118096135,118096202,118096233,118096300,118554675,118554742,118554773,118554840,182341246,182341247,182341248,182341250,182341251,182341252,182341253,182341254,182341255,182341804,182342416,182425935,182425936,182425937,182425938,182425940,182425941,182425942,182425943,182425944,183074021,183074022,183074023,183074024,183074025,183156932,183157544,)
BOTH=(167179027,167179113)
HEAD=struct.Struct("<16s4I9Q")
PACK=struct.Struct("<QQ")
TEMP=268780

def counts(op):
    a=(op>>4)&3
    return np.array([len(op),np.count_nonzero(a==3),np.count_nonzero(a==2),np.count_nonzero(a==1),
                     np.count_nonzero(((op&64)!=0)&((op&127)!=6)&((op&127)!=7)),
                     np.count_nonzero(op&128),0,0,0],dtype='int64')
def geometry(n):
    return np.asarray([n[0],4*n[1],4*n[1],4*n[1],4*n[2],4*n[2],4*n[3],4*n[4],4*n[5]])
def encode(ops):
    planes=[bytearray() for _ in range(9)]
    for code,qubits,bit,cond in ops:
        planes[0].append(code)
        first={1:6,2:4,3:1}.get(len(qubits),0)
        for i,q in enumerate(qubits): planes[first+i]+=struct.pack("<I",q)
        if bit is not None: planes[7]+=struct.pack("<I",bit)
        if cond is not None: planes[8]+=struct.pack("<I",cond)
    return planes

def rebuild(parent, output):
    data=np.memmap(parent,dtype='u1',mode='r')
    if hashlib.sha256(data).hexdigest()!=PARENT: raise ValueError("parent hash mismatch")
    magic,v,q,b,r,*n=HEAD.unpack_from(data)
    if (v,q,b,n[0])!=(2,889,268780,183349037): raise ValueError("parent geometry mismatch")
    p=HEAD.size
    for i in range(r):
        tag,size=PACK.unpack_from(data,p)
        if tag!=0: raise ValueError("register packet")
        p+=16+size
    reg_end=p
    planes=[]
    for i,size in enumerate(geometry(n),1):
        if PACK.unpack_from(data,p)!=(i,size): raise ValueError("plane geometry")
        planes.append(data[p+16:p+16+size]);p+=16+size
    footer=data[p:]
    ops=planes[0]
    cur=0;dimensions=np.array(n,dtype='int64');from_pc=np.zeros(9,dtype='int64')
    changes=[]
    def at_offset(start,end):
        total=np.zeros(9,dtype='int64')
        for k in range(start,end,1<<20): total+=counts(ops[k:min(end,k+(1<<20))])
        return geometry(total)
    def u32(plane,offset): return struct.unpack_from("<I",planes[plane],offset)[0]
    for pc in sorted(HMR_PCS+BOTH):
        from_pc+=at_offset(cur,pc)
        c=int(ops[pc])
        if c!=49: raise ValueError(f"expected CCX: {pc=} {c=}")
        abc=tuple(u32(i,from_pc[i]) for i in (1,2,3))
        lost=counts(ops[pc:pc+1])
        if pc in HMR_PCS:
            a,bq,t=abc
            rep=[(80,(t,),TEMP,None),(160,(a,bq),None,TEMP),(64,(),TEMP,None)]
        elif pc==BOTH[0]:
            rep=[]
        else:
            if abc!=(570,431,775): raise ValueError(f"unexpected transport origin {abc}")
            rep=[(33,(357,775),None,None),(49,(570,431,357),None,None),(33,(357,775),None,None)]
        pl=encode(rep)
        added=counts(np.frombuffer(pl[0],dtype='u1'))
        if not np.array_equal(geometry(added),[len(x) for x in pl]): raise ValueError("replacement encoding")
        next_pc=from_pc+geometry(lost)
        changes.append((from_pc.copy(),next_pc.copy(),pl))
        dimensions+=added-lost
        cur=pc+1;from_pc=next_pc
    temp=output.with_name(output.name+".part")
    h=hashlib.sha256()
    try:
        with temp.open("wb") as file, zstd.ZstdCompressor(level=7,threads=4).stream_writer(file,closefd=False) as z:
            def write(x):
                h.update(x); z.write(x)
            def chunk(x):
                for i in range(0,len(x),4<<20): write(x[i:i+(4<<20)])
            write(HEAD.pack(magic,v,q,b+1,r,*dimensions))
            chunk(data[HEAD.size:reg_end])
            for j,(size,plane) in enumerate(zip(geometry(dimensions),planes)):
                write(PACK.pack(j+1,size));i=0
                for frm,to,pl in changes:
                    chunk(plane[i:frm[j]]);write(pl[j]);i=to[j]
                chunk(plane[i:])
            chunk(footer)
        if h.hexdigest()!=RESULT: raise ValueError("result hash mismatch: "+h.hexdigest())
        os.replace(temp,output)
    finally: temp.unlink(missing_ok=True)
    print(h.hexdigest())
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("parent",type=Path);a.add_argument("out",type=Path)
    x=a.parse_args();rebuild(x.parent,x.out)
