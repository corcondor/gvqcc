"""Independent KMB v2 replay and exact rejected-patch reconstruction.
Original builder: Syed Asad Ali. See NOTICE and LICENSE.txt.
Research only; this is not KickMix or the official verifier.
"""
import argparse, hashlib, json, math, struct
from pathlib import Path
from collections import defaultdict
import numpy as np

def parse(path):
    d=Path(path).read_bytes()
    h=struct.unpack_from('<16s4I9Q',d)
    assert h[0]==bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf') and h[1]==2
    p=104; a={}
    while p<len(d):
        k,n=struct.unpack_from('<QQ',d,p);p+=16;a[k]=d[p:p+n];p+=n
    assert p==len(d)
    it={k:iter(struct.unpack('<'+'I'*(len(a[k])//4),a[k])) for k in range(2,10)}
    angles=iter(int.from_bytes(a[10][i:i+16],'little') for i in range(0,len(a[10]),16))
    ops=[]
    for o in a[1]:
        ar=(o&0x30)>>4
        q=tuple(next(it[k]) for k in {0:[],1:[7],2:[5,6],3:[2,3,4]}[ar])
        b=next(it[8]) if o&64 else None;c=next(it[9]) if o&128 else None
        w=next(angles) if o&127==19 else None
        ops.append((o,q,b,c,w))
    return h,a,ops

def replay(ops,x,hook=lambda *a:None,seed=None):
    n=len(x);mask=(1<<n)-1
    def pack(y):return int.from_bytes(np.packbits(y,bitorder='little').tobytes(),'little')
    def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((n+7)//8,'little'),np.uint8),bitorder='little')[:n]
    q=[pack((x>>i)&1) if i<22 else 0 for i in range(36)]
    b=[0]*2146;stack=[mask];sign=0;rot=[];rng=np.random.default_rng(seed);paid=0
    for i,(o,qs,bt,bc,w) in enumerate(ops):
        k=o&127;a=stack[-1];a=a&b[bc] if o&128 else a
        hook(i,q,a)
        if k==1:
            if o&128:stack.append(a)
            else:stack.pop()
        elif k==0:sign^=a
        elif k==16:sign^=a&q[qs[0]]
        elif k==17:q[qs[0]]^=a
        elif k==18:q[qs[0]]&=~a
        elif k==19:rot.append((i,w,a&q[qs[0]]))
        elif k==32:sign^=a&q[qs[0]]&q[qs[1]]
        elif k==33:q[qs[1]]^=a&q[qs[0]]
        elif k==34:
            z=a&(q[qs[0]]^q[qs[1]]);q[qs[0]]^=z;q[qs[1]]^=z
        elif k==48:sign^=a&q[qs[0]]&q[qs[1]]&q[qs[2]];paid+=a.bit_count()
        elif k==49:q[qs[2]]^=a&q[qs[0]]&q[qs[1]];paid+=a.bit_count()
        elif k==50:
            z=a&q[qs[0]]&(q[qs[1]]^q[qs[2]]);q[qs[1]]^=z;q[qs[2]]^=z;paid+=a.bit_count()
        elif k==80:
            coin=0 if seed is None else (pack(rng.integers(0,2,n,dtype=np.uint8)) if n<=131072 else (mask if rng.integers(0,2) else 0))
            b[bt]=(b[bt]&~a)|(coin&a);sign^=coin&a&q[qs[0]];q[qs[0]]&=~a
        elif k==64:b[bt]&=~a
        elif k==65:b[bt]|=a
        elif k==66:b[bt]^=a
        else:raise ValueError(o)
    assert len(stack)==1
    errors=0
    for i,v in enumerate(q):errors|=v^(pack((x>>i)&1) if i<22 else 0)
    return rot,sign,errors.bit_count(),paid/n,unpack

def rebuild(parent,receipt,output):
    p=json.loads(Path(receipt).read_text())
    assert hashlib.sha256(Path(parent).read_bytes()).hexdigest()==p['parent_sha']
    h,packets,ops=parse(parent)
    changes={int(k):int(v) for k,v in p['angle_changes'].items()}
    new=[]
    for i,(o,q,b,c,w) in enumerate(ops):
        if i!=p['removed_op']:new.append((o,q,b,c,changes.get(i,w)))
    cols=defaultdict(bytearray)
    for o,q,b,c,w in new:
        cols[1].append(o)
        for k,v in zip({0:[],1:[7],2:[5,6],3:[2,3,4]}[(o&0x30)>>4],q):cols[k]+=struct.pack('<I',v)
        if b is not None:cols[8]+=struct.pack('<I',b)
        if c is not None:cols[9]+=struct.pack('<I',c)
        if w is not None:cols[10]+=w.to_bytes(16,'little')
    cols[0]=packets[0];cols[11]=packets[11]
    hh=list(h);hh[5]=len(new);hh[8]=len(cols[7])//4;hh[11]=len(cols[10])//16
    data=struct.pack('<16s4I9Q',*hh)+b''.join(struct.pack('<QQ',k,len(cols[k]))+cols[k] for k in range(12))
    assert hashlib.sha256(data).hexdigest()==p['candidate_sha']
    Path(output).write_bytes(data)
    assert parse(output)[2]==new
    return new

def reference(x):
    r=[math.isqrt((1<<130)//int(i)) for i in x]
    return np.array([((v+1)>>1)%2**64 for v in r],np.uint64),np.array([v>>25 for v in r],np.int64)

def check(ops,x,seed):
    target,tol=reference(x)
    ro,sg,restore,paid,u=replay(ops,x,seed=seed)
    hi=u(sg).astype(np.uint64)<<np.uint64(63);lo=np.zeros(len(x),np.uint64)
    for i,w,b in ro:
        act=u(b).astype(np.uint64);newlo=lo+act*np.uint64(w&((1<<64)-1))
        hi+=act*np.uint64(w>>64)+(newlo<lo);lo=newlo
    hi+=(lo>=np.uint64(1<<63))
    m=tol-abs((hi-target).view(np.int64))
    return dict(seed=seed,restore=restore,errors=int((m<0).sum()),margin_units=int(m.min()),paid=paid,first_bad=(np.flatnonzero(m<0)[:20]+1).tolist())

def capture(parent):
    x=np.arange(1,3133453,dtype=np.uint32)
    _,_,ops=parse(parent);rot,s,e,p,u=replay(ops,x)
    A=np.column_stack([u(b) for i,w,b in rot]);idx=np.array([i for i,w,b in rot])
    weights=np.array([((w+(1<<63))>>64)%2**64 for i,w,b in rot],np.uint64).view(np.int64)
    phase=u(s).astype(np.uint64)<<np.uint64(63)
    for j,w in enumerate(weights):phase+=A[:,j].astype(np.uint64)*np.uint64(int(w)%2**64)
    target,tol=reference(x);err=(phase-target).view(np.int64);margin=tol-abs(err)
    return x,ops,A,idx,weights,err,tol,margin

def rank_audit(parent):
    x,ops,A,idx,weights,err,tol,margin=capture(parent)
    lost=[int(np.where(idx==i)[0][0]) for i in (10960,11505)]
    base=err.copy()
    for j in lost:base-=A[:,j].astype(np.int64)*weights[j]
    req=int(margin.min());w=sum(int(weights[j]) for j in lost)
    m0=tol-abs(base);m1=tol-abs(base+w);pos=np.flatnonzero(m0<req);neg=np.flatnonzero(m1<req)
    rng=np.random.default_rng(13)
    ids=np.unique(np.r_[rng.choice(pos,1024,replace=False),rng.choice(neg,1024,replace=False),np.flatnonzero((m0<req)&(A[:,lost[1]]==0)),np.flatnonzero((m1<req)&(A[:,lost[1]]==1))])
    xs=x[ids];mask=(1<<len(xs))-1;target=int.from_bytes(np.packbits(m0[ids]<req,bitorder='little').tobytes(),'little')
    assert not np.any((m0[ids]<req)&(m1[ids]<req))
    depth=0;states=set();matches=[];quad=[]
    def fit(cols,v):
        piv={}
        for a in cols:
            while a:
                k=a.bit_length()-1
                if k not in piv:piv[k]=a;break
                a^=piv[k]
        while v:
            k=v.bit_length()-1
            if k not in piv:return False
            v^=piv[k]
        return True
    def hook(i,q,a):
        nonlocal depth
        if depth==0:
            s=tuple(q)
            if s not in states:
                states.add(s)
                if fit([mask]+q,target):matches.append(i)
            if i in (8953,8998,10918,10919,10960,11084,11337,11480,11505,11643):
                quad.append((i,fit([mask]+q+[q[j]&q[k] for j in range(36) for k in range(j)],target)))
        if ops[i][0]==129:depth+=1
        elif ops[i][0]==1:depth-=1
    replay(ops,xs,hook)
    return dict(care_sample=len(xs),states=len(states),affine_matches=matches,quadratic=quad,margin_units=req,angle_units=w)

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('parent');a.add_argument('--receipt',default='candidate_receipt.json');a.add_argument('--output',default='rejected32.kmb');a.add_argument('--rank',action='store_true');a.add_argument('--verify',action='store_true');v=a.parse_args()
    new=rebuild(v.parent,v.receipt,v.output)
    if v.rank:print(json.dumps(rank_audit(v.parent),indent=2))
    if v.verify:
        xs=np.arange(1,3133453,dtype=np.uint32)
        _,_,old=parse(v.parent)
        print(json.dumps({k:[check(o,xs,s) for s in (None,20261212)] for k,o in [('parent',old),('candidate',new)]},indent=2))
