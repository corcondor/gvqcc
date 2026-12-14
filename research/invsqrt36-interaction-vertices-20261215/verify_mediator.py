#!/usr/bin/env python3
"""Pinned InvSqrt36 interaction experiment, standard library only. Not a verifier run.
Reproduces the fixed-history dual witness, formal clean-entry check, rank-6
controlled-linear block and byte-level early-HMR reorder. Parent not bundled.
"""
import argparse, hashlib, itertools, json, random, struct, zipfile
from pathlib import Path

SHA = '34176c1ee08bbabf941123ceb78665bdba2eef33d29bcfe3a0b8392bb0d36ba6'
CHILD = '6ceb399fc85cfba0929201f11d7a81e78ab69d5cb980a1b05f1b4ed9ad03ef85'
N = 3133452
ORDER = [13474,13485,13486,13488,13475,13489,13490,13476,13477,13478,13479,13480,13481,13482,13483,13484,13487]


def read(path):
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            fs = [s for s in z.namelist() if s.endswith('.kmb')]
            assert len(fs) == 1
            return z.read(fs[0])
    return Path(path).read_bytes()


def decode(raw):
    h = struct.unpack_from('<16s4I9Q',raw)
    assert h[0].hex() == 'd750c7d5c329d326e3cc9f6834f2b8bf' and h[1:3] == (2,36)
    p = 104; pack = {}; records = []
    while p < len(raw):
        k,n = struct.unpack_from('<QQ',raw,p); p += 16
        v = raw[p:p+n]; p += n; records.append((k,v))
        if k: pack[k] = v
    assert p == len(raw) and len(pack[1]) == h[5]
    it = {k:iter(struct.unpack('<%dI'%(len(pack[k])//4),pack[k])) for k in range(2,10)}
    ops=[]
    for o in pack[1]:
        qs=tuple(next(it[k]) for k in {0:[],1:[7],2:[5,6],3:[2,3,4]}[(o>>4)&3])
        ops.append((o,qs,next(it[8]) if o&64 else None,next(it[9]) if o&128 else None))
    assert all(next(i,None) is None for i in it.values())
    return ops, records


def encode(raw,records,ops):
    p={1:bytearray(),**{k:[] for k in range(2,10)}}
    for o,qs,b,c in ops:
        p[1].append(o)
        for k,v in zip({0:[],1:[7],2:[5,6],3:[2,3,4]}[(o>>4)&3],qs):p[k].append(v)
        if b is not None:p[8].append(b)
        if c is not None:p[9].append(c)
    out=bytearray(raw[:104])
    for k,v in records:
        if k==1:u=bytes(p[1])
        elif 2<=k<=9:u=struct.pack('<%dI'%len(p[k]),*p[k])
        else:u=v
        assert len(u)==len(v);out+=struct.pack('<QQ',k,len(u))+u
    return bytes(out)


def add(a,b):
    if not a:return b
    if not b:return a
    s=a.copy()
    for k,v in b.items():
        w=s.get(k,0)^v
        if w:s[k]=w
        else:s.pop(k,None)
    return s


def mul(a,b):
    if a==b:return a
    s={}
    for k,v in a.items():
        for l,w in b.items():
            j=k|l;t=s.get(j,0)^(v&w)
            if t:s[j]=t
            else:s.pop(j,None)
    return s


def prefix(ops, xs=None):
    # ANF in distinct HMR variables; each coefficient is a packed input bit vector.
    n=N if xs is None else len(xs);mask=(1<<n)-1;one={0:mask};zero={}
    if xs is None:
        def val(j):
            s='a' if j==0 else 'c' if j==1 else 'f'*(1<<(j-2))+'0'*(1<<(j-2))
            return (int(s*((n+1+4*len(s)-1)//(4*len(s))),16)>>1)&mask
    else:
        def val(j):return sum(((x>>j)&1)<<i for i,x in enumerate(xs))
    q=[{0:val(j)} if j<22 else zero for j in range(36)];cl={};stack=[];g=one;coins=0;bad=0
    for i,(o,qs,b,c) in enumerate(ops[:13473],1):
        t=o&127;h=mul(g,cl.get(c,zero)) if c is not None else g
        if t==1:
            if c is not None:stack.append(g);g=h
            else:g=stack.pop()
        elif t==17:q[qs[0]]=add(q[qs[0]],h)
        elif t==33:a,d=qs;q[d]=add(q[d],mul(h,q[a]))
        elif t==49:a,b0,d=qs;q[d]=add(q[d],mul(h,mul(q[a],q[b0])))
        elif t in (34,50):
            if t==50:a,b0,d=qs;h=mul(h,q[a])
            else:b0,d=qs
            v=mul(h,add(q[b0],q[d]));q[b0]=add(q[b0],v);q[d]=add(q[d],v)
        elif t==80:
            a=qs[0];r={1<<coins:mask} if xs is None else one if i==13448 else zero;coins+=1
            cl[b]=add(mul(h,r),mul(add(one,h),cl.get(b,zero)));q[a]=mul(add(one,h),q[a])
        elif t==18:
            a=qs[0];bad+=bool(mul(h,q[a]));q[a]=mul(add(one,h),q[a])
        elif t==64:cl[b]=mul(add(one,h),cl.get(b,zero))
        elif t==65:cl[b]=add(cl.get(b,zero),mul(h,add(one,cl.get(b,zero))))
        elif t==66:cl[b]=add(cl.get(b,zero),h)
        elif t in (0,16,19,32,48,6,7,23,71):pass
        else:raise ValueError(hex(o))
    assert g==cl[1380] and stack==[one]
    return q,g,coins,bad,mask


def basis(vs):
    B={}
    for v in vs:
        while v:
            p=v.bit_length()-1
            if p not in B:B[p]=v;break
            v^=B[p]
    return B


def dual(B,target):
    r=target
    for p in sorted(B,reverse=True):
        if r>>p&1:r^=B[p]
    if not r:return None
    w=1<<(r.bit_length()-1)
    for p in sorted(B):
        if (w&B[p]).bit_count()&1:w^=1<<p
    assert all((w&v).bit_count()%2==0 for v in B.values()) and (w&target).bit_count()%2==1
    return w


def witness(ops):
    rng=random.Random(937);xs=list(range(1,8193))+[rng.randrange(1,N+1) for _ in range(8192)]
    Q,g,_,_,M=prefix(ops,xs);assert g=={0:M}
    assert all(set(v)<={0} for v in Q)
    q=[v.get(0,0) for v in Q];a,b,t,u,v=[q[i] for i in (9,7,30,15,34)];assert t==0
    target=(t^(a&b))&u&v
    def cols(d):
        yield M
        for j in range(1,d+1):
            for c in itertools.combinations(range(36),j):
                f=M
                for i in c:f&=q[i]
                yield f
    B1=basis(cols(1));w1=dual(B1,t^(a&b));B3=basis(cols(3));w=dual(B3,target)
    assert w is not None and w1 is not None
    assert all((w&v).bit_count()%2==0 for v in cols(3))
    wi=[x for i,x in enumerate(xs) if w>>i&1];w1i=[x for i,x in enumerate(xs) if w1>>i&1]
    assert len(wi)==len(set(wi))==2588 and len(w1i)==14
    return {'fixed_history':'HMR op13448=1, other raw HMR=0','panel':len(xs),'affine_rank':len(B1),'cubic_rank':len(B3),'witness_inputs':wi,'data_witness_inputs':w1i,'target_support':target.bit_count()}


def local(ops,init,m,en):
    q=init.copy();p=0;cl={1380:en};h=0
    for o,qs,b,c in ops:
        if not (en and (cl.get(c,0) if c is not None else 1)):continue
        t=o&127
        if t==0:p^=1
        elif t==16:p^=q[qs[0]]
        elif t==32:a,d=qs;p^=q[a]&q[d]
        elif t==48:a,d,e=qs;p^=q[a]&q[d]&q[e]
        elif t==49:a,d,e=qs;q[e]^=q[a]&q[d]
        elif t==80:a=qs[0];p^=m&q[a];q[a]=0;cl[b]=m;h+=1
        else:raise ValueError(t)
    return q,p,cl,h


def conditional_rank(ops):
    # Strip the common selector q17. Input and output affine maps on 35 lines.
    out=[]
    for s in (0,1):
        q=[1<<i if i!=17 else 0 for i in range(36)]
        for o,qs,_,_ in ops[7456:7472]:
            if o==33:a,d=qs;q[d]^=q[a]
            elif o==49:a,b,d=qs;assert a==17;q[d]^=q[b] if s else 0
            else:raise ValueError(o)
        out.append(q)
    return len(basis(a^b for a,b in zip(*out)))


def main():
    ap=argparse.ArgumentParser();ap.add_argument('parent');ap.add_argument('--out',required=True);ap.add_argument('--receipt',required=True);a=ap.parse_args()
    raw=read(a.parent);assert hashlib.sha256(raw).hexdigest()==SHA;ops,records=decode(raw)
    old=ops[13473:13490];new=[ops[i-1] for i in ORDER];assert sorted(ORDER)==list(range(13474,13491))
    assert ops[13472]==(129,(),None,1380) and ops[13490]==(1,(),None,None)
    touched=sorted({q for o in old for q in o[1]});checks=0
    for b in itertools.product((0,1),repeat=len(touched)):
        for m,en in itertools.product((0,1),repeat=2):
            z=dict(zip(touched,b));assert local(old,z,m,en)==local(new,z,m,en);checks+=1
    q,g,n,bad,_=prefix(ops);assert n==813 and not mul(g,q[30]) and not bad
    child_ops=ops[:13473]+new+ops[13490:];child=encode(raw,records,child_ops)
    assert decode(child)[0]==child_ops and hashlib.sha256(child).hexdigest()==CHILD
    r=conditional_rank(ops);assert r==6
    rec={'parent_sha256':SHA,'candidate_sha256':CHILD,'ops':len(ops),'local_checks':checks,'domain':N,'formal_prefix_coins':n,'active_q30_zero':True,'prefix_reset_failures':bad,'conditional_linear_rank':r,'old_hmr':13489,'new_hmr':13479,'paid_delta':0,'official_verifier':'not run','witness':witness(ops)}
    Path(a.out).write_bytes(child);Path(a.receipt).write_text(json.dumps(rec,indent=2)+'\n')
    print({k:v for k,v in rec.items() if k!='witness'})
    print({k:v for k,v in rec['witness'].items() if not k.endswith('inputs')})
    print('witness sizes:',len(rec['witness']['witness_inputs']),len(rec['witness']['data_witness_inputs']))

if __name__=='__main__':main()
