"""Read complete physical arithmetic runs without a raw multi-GB disk copy."""
from pathlib import Path
import hashlib,json,struct,sys
import numpy as np
import zstandard

def extract(path,intervals):
    intervals=sorted(intervals,key=lambda x:x['start']);rows=[];total=np.zeros(256,dtype=np.int64);digest=hashlib.sha256()
    with path.open('rb') as f,zstandard.ZstdDecompressor().stream_reader(f) as s:
        def read(n):
            b=s.read(n);assert len(b)==n;digest.update(b);return b
        def skip(n):
            while n:k=min(n,4<<20);read(k);n-=k
        read(104)
        while True:
            h=s.read(16)
            if not h:break
            digest.update(h);tag,n=struct.unpack('<QQ',h)
            if tag==1:
                at=0
                for v in intervals:
                    lo,hi=v['start'],v['end']
                    while at<lo:
                        a=np.frombuffer(read(min(lo-at,1000000)),dtype=np.uint8);total+=np.bincount(a,minlength=256);at+=len(a)
                    ops=np.frombuffer(read(hi-lo),dtype=np.uint8).copy();at=hi
                    rows.append(dict(**v,ops=ops,before=total.copy(),columns={}))
                    total+=np.bincount(ops,minlength=256)
                skip(n-at)
            elif 2<=tag<=9:
                at=0
                for v in rows:
                    before=v['before'];ops=v['ops'];arity=(ops&48)>>4
                    uses=(arity==3 if tag in (2,3,4) else arity==2 if tag in (5,6) else arity==1 if tag==7 else ((ops&64)!=0)&((ops&127)!=6)&((ops&127)!=7) if tag==8 else (ops&128)!=0)
                    def used(op):
                        a=(op&48)>>4;b=op&127
                        return a==3 if tag in (2,3,4) else a==2 if tag in (5,6) else a==1 if tag==7 else bool(op&64) and b not in (6,7) if tag==8 else bool(op&128)
                    offset=sum(int(c) for i,c in enumerate(before) if used(i))*4;count=int(uses.sum());assert offset>=at;skip(offset-at)
                    v['columns'][tag]=np.frombuffer(read(count*4),dtype='<u4').copy();at=offset+count*4
                skip(n-at)
            else:skip(n)
    assert digest.hexdigest()=='233ab1f8696576cc77e1d5cf56e1a78ac491cb8250c364c65bf45ef48a1be432'
    for v in rows:
        op=v['ops'];columns=v.pop('columns');a=np.zeros(len(op),dtype=np.uint32);b=a.copy();t=a.copy();three=op==49;two=~three
        a[three]=columns[2];b[three]=columns[3];t[three]=columns[4];a[two]=columns[5];b[two]=columns[6]
        v.update(a=a,b=b,t=t);del v['before']
    return rows

def audit(row,reverse=False):
    linear=[1<<i for i in range(900)];quadratic=[0]*900;atoms={};pieces=[];count=0;start=0;direction=range(len(row['ops'])-1,-1,-1) if reverse else range(len(row['ops']))
    for step,i in enumerate(direction):
        op=int(row['ops'][i]);a=int(row['a'][i]);b=int(row['b'][i]);t=int(row['t'][i])
        if op==33:linear[b]^=linear[a];quadratic[b]^=quadratic[a]
        elif op==34:linear[a],linear[b]=linear[b],linear[a];quadratic[a],quadratic[b]=quadratic[b],quadratic[a]
        else:
            if quadratic[a] or quadratic[b]:
                pieces.append(dict(offset_start=start,offset_end=step,paid=count,quadratic_rank=len(atoms)))
                linear=[1<<i for i in range(900)];quadratic=[0]*900;atoms={};count=0;start=step
            key=tuple(sorted((linear[a],linear[b])));idx=atoms.setdefault(key,len(atoms));quadratic[t]^=1<<idx;count+=1
    pieces.append(dict(offset_start=start,offset_end=len(row['ops']),paid=count,quadratic_rank=len(atoms)))
    return dict(start=row['start'],end=row['end'],paid=row['paid'],reverse=reverse,pieces=len(pieces),top_pieces=sorted(pieces,key=lambda v:v['paid'],reverse=True)[:8])

if __name__=='__main__':
    source,intervals,out=map(Path,sys.argv[1:]);rows=extract(source,json.loads(intervals.read_text())[:12]);result=[]
    for row in rows:
        for rev in [False,True]:result.append(audit(row,rev));print(json.dumps(result[-1]),flush=True)
    out.write_text(json.dumps(result,indent=2)+'\n')
