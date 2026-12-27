#!/usr/bin/env python3
"""Exact native-KMB v2 complement lowering for rejected 781a0ced tape.
Only classical instructions/indices change, never quantum gates.
Original builder Syed Asad Ali (Apache-2.0); preserve inherited NOTICE.
"""
import argparse, hashlib, mmap, struct
from pathlib import Path
import numpy as np
OLD='781a0ced6f7d97e8ff99be4978a1a3a61b62e09a95880c3fdceb2203b0c29760'
NEW='5c72489e412dbd961ef7d52ccddd6d24fcdbf71fc0c4505ea4614ef7f4960f33'
FLAGS={693987:694080,693988:694081}
H=struct.Struct('<16s4I9Q'); P=struct.Struct('<QQ')
def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def lower(src,dst):
    assert src.resolve()!=dst.resolve() and sha(src)==OLD
    with src.open('rb') as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm:
        h=list(H.unpack_from(mm)); assert h[1:4]==[2,900,694080]
        sec=[]; pos=H.size
        while pos<len(mm):
            t,n=P.unpack_from(mm,pos);pos+=P.size;sec.append((t,pos,n));pos+=n
        col={t:(p,n) for t,p,n in sec if t}
        cond=np.frombuffer(mm,dtype='<u4',offset=col[9][0],count=col[9][1]//4)
        hits=[]
        for lo in range(0,len(cond),4000000):
            x=cond[lo:lo+4000000];hits.extend((lo+int(i),int(x[i])&0x7fffffff) for i in np.flatnonzero(x>>31))
        del x,cond
        assert len(hits)==42 and {f for _,f in hits}==set(FLAGS)
        ops=np.frombuffer(mm,dtype='u1',offset=col[1][0],count=col[1][1]);patch={1:[],8:[],9:[]};ci=bi=done=0
        for lo in range(0,len(ops),4000000):
            s=ops[lo:lo+4000000];c=np.flatnonzero(s&128)
            while done<len(hits) and hits[done][0]<ci+len(c):
                j,flag=hits[done];k=int(c[j-ci]);assert int(s[k])==129
                b=bi+int(np.count_nonzero(s[:k]&64));nf=FLAGS[flag]
                patch[1].append((lo+k,lo+k+1,bytes((65,194,129))))
                patch[8].append((4*b,4*b,struct.pack('<II',nf,nf)))
                patch[9].append((4*j,4*j+4,struct.pack('<II',flag,nf)))
                done+=1
            ci+=len(c);bi+=int(np.count_nonzero(s&64))
        assert done==42 and ci*4==col[9][1] and bi*4==col[8][1]
        del s,ops,c
        h[3]=694082;h[5]+=84;h[9]+=84;h[10]+=42
        def copy(out,a,b):
            for j in range(a,b,4*1024*1024):out.write(mm[j:min(b,j+4*1024*1024)])
        with dst.open('wb') as out:
            out.write(H.pack(*h))
            for t,p,n in sec:
                changes=patch.get(t,[]);out.write(P.pack(t,n+sum(len(v)-(b-a) for a,b,v in changes)))
                cur=0
                for a,b,v in changes:
                    assert cur<=a;copy(out,p+cur,p+a);out.write(v);cur=b
                copy(out,p+cur,p+n)
    digest=sha(dst);assert digest==NEW,digest
    print('Native complement lowering PASS: 42 flags, +84 classical ops, +2 bits, SHA256',digest)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('src',type=Path);p.add_argument('dst',type=Path);a=p.parse_args();lower(a.src,a.dst)
