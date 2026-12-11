#!/usr/bin/env python3
"""DQI raw-S -> WB samples -> one genuine rank-pivot update. Research only."""
from array import array
from collections import Counter
from functools import lru_cache
import argparse, hashlib, json, random, struct
from pathlib import Path

M=12
QBASE=840
QNONLIN=887
A=tuple(range(64,128))+tuple(range(128,134))
GF=(1<<M)
MOD=0x1053
I12=tuple(1<<i for i in range(12))
REGMASK=0x80000000
MAGIC=bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")
@lru_cache(None)
def mul(a,b):
    s=0
    while b:
        if b&1:s^=a
        b>>=1
        a<<=1
        if a&GF:a^=MOD
    return s
def pw(a,k):
    u=1
    while k:
        if k&1:u=mul(u,a)
        a=mul(a,a);k>>=1
    return u
def inv(a): return pw(a,4094)
def tr(a):
    s=0
    for _ in range(12):
        s^=a;a=mul(a,a)
    assert s in (0,1)
    return s
def bits(z):
    while z:
        low=z&-z;yield low.bit_length()-1;z^=low
def apply(cols,x):
    v=0
    for b in bits(x):v^=cols[b]
    return v
def diag_cols(c): return tuple(mul(c,e) for e in I12)
def fold_add(a,b):
    out=[0]*max(len(a),len(b))
    for i,v in enumerate(a):out[i]^=v
    for i,v in enumerate(b):out[i]^=v
    while out and not out[-1]:out.pop()
    return out
def polmul(a,b):
    if not a or not b:return []
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]^=mul(x,y)
    while z and not z[-1]:z.pop()
    return z
def ev(V,x):
    y=0
    for v in reversed(V):y=mul(y,x)^v
    return y
def vanish(S):
    V=[1]
    for a in S:V=polmul(V,[a,1])
    return V

def word(i):return tuple(range(12*i,12*i+12))
def cross(g,src,dst,cols):
    assert set(src).isdisjoint(dst)
    g.extend((33,src[i],dst[j]) for i,v in enumerate(cols) for j in bits(v))

def in_place(g,qs,cols):
    n=len(qs);assert len(cols)==n
    rows=[sum(((a>>i)&1)<<j for j,a in enumerate(cols)) for i in range(n)]
    ops=[]
    for p in range(n):
        j=next(j for j in range(p,n) if rows[j]>>p&1)
        if j!=p:
            rows[j],rows[p]=rows[p],rows[j]
            ops.append((34,qs[j],qs[p]))
        for j in range(n):
            if j!=p and rows[j]>>p&1:
                rows[j]^=rows[p]
                ops.append((33,qs[p],qs[j]))
    assert rows==[1<<i for i in range(n)]
    g.extend(reversed(ops))

def eval_net(g,points,base=0):
    n=len(points)
    if n==1:return
    h=1<<((n-1).bit_length()-1);k=n-h
    V=vanish(points[:h]);assert len(V)==h+1
    for i in reversed(range(k)):
        for j,v in enumerate(V[:-1]):
            if v:cross(g,word(base+h+i),word(base+i+j),diag_cols(v))
    scales=[ev(V,a) for a in points[h:]]
    if k==h and len(set(scales))==1:
        # U=V*Q+R. On the right coset, V has one common nonzero value.
        for i in range(k):
            in_place(g,word(base+h+i),diag_cols(scales[0]))
            cross(g,word(base+i),word(base+h+i),I12)
        eval_net(g,points[:h],base)
        eval_net(g,points[h:],base+h)
    else:
        eval_net(g,points[h:],base+h)
        for j,a in enumerate(points[h:]):
            target=word(base+h+j)
            in_place(g,target,diag_cols(scales[j]))
            v=1
            for i in range(h):
                cross(g,word(base+i),target,diag_cols(v))
                v=mul(v,a)
        eval_net(g,points[:h],base)

def raw_net():
    E=[];eval_net(E,A)
    pairs=tuple(sum(tr(mul(x,y))<<j for j,y in enumerate(I12)) for x in I12)
    invert_pairs=[0]*4096
    for x in range(4096):invert_pairs[apply(pairs,x)]=x
    Vp=tuple(v if i%2==0 else 0 for i,v in enumerate(vanish(A)[1:]))
    result=[]
    for i in range(70):in_place(result,word(i),pairs)
    result.extend((op,b,a) for op,a,b in E)
    for i,a in enumerate(A):
        scale=ev(Vp,a)
        in_place(result,word(i),tuple(mul(scale,invert_pairs[x]) for x in I12))
    return result

# GF64 tower inverse: conjugate(a+b*theta)=(a+b)+b*theta,
# norm=a^2+ab+c*b^2. Represent all subfield arithmetic in six bits.
G=pw(2,65)
SUB=tuple(pw(G,k) for k in range(6))
SUB_INV={apply(SUB,i):i for i in range(64)}
assert len(SUB_INV)==64
THETA=next(x for x in range(2,4096) if pw(x,64)^x==1)
C=mul(THETA,THETA)^THETA
TOWER=SUB+tuple(mul(THETA,v) for v in SUB)
POLY2TOWER=[0]*4096
for i in range(4096):
    POLY2TOWER[apply(TOWER,i)]=i
ANF=[SUB_INV[inv(apply(SUB,x))] for x in range(64)]
for i in range(6):
    for x in range(64):
        if x>>i&1:ANF[x]^=ANF[x^(1<<i)]
TEMP=tuple(range(840,852))
INV=tuple(range(852,864))
NORM=tuple(range(864,870))
GREC=tuple(range(870,876))
ANC=tuple(range(876,886))
FLAG=886

def control_xor(g,selectors,dst,coeff,anc):
    if not coeff:return
    targets=[dst[j] for j in bits(coeff)]
    n=len(selectors)
    if n<=1:
        for t in targets:g.append((17,t) if not n else (33,selectors[0],t))
    else:
        if len(targets)==1:
            chain=[]
            for i in range(n-2):chain.append((49,selectors[0] if i==0 else anc[i-1],selectors[i+1],anc[i]))
            g.extend(chain)
            g.append((49,selectors[0] if n==2 else anc[n-3],selectors[-1],targets[0]))
        else:
            chain=[]
            for i in range(n-1):chain.append((49,selectors[0] if i==0 else anc[i-1],selectors[i+1],anc[i]))
            g.extend(chain)
            g.extend((33,anc[n-2],t) for t in targets)
        g.extend(reversed(chain))

def prod(g,a,b,dst,ca,cb,project=lambda x:x):
    for i,x in enumerate(ca):
        for j,y in enumerate(cb):
            control_xor(g,(a[i],b[j]),dst,project(mul(x,y)),ANC)

def xor_inv(g,src,dst):
    cv=[];in_place(cv,src,tuple(POLY2TOWER[x] for x in I12))
    g.extend(cv)
    a,b=src[:6],src[6:]
    n=[];cross(n,a,NORM,[SUB_INV[mul(x,x)] for x in SUB]);cross(n,b,NORM,[SUB_INV[mul(C,mul(x,x))] for x in SUB])
    prod(n,a,b,NORM,SUB,SUB,SUB_INV.__getitem__)
    r=[]
    for x,f in enumerate(ANF):control_xor(r,tuple(NORM[j] for j in bits(x)),GREC,f,ANC)
    g.extend(n);g.extend(r)
    g.extend((33,v,u) for u,v in zip(a,b))
    prod(g,GREC,a,dst,SUB,SUB)
    prod(g,GREC,b,dst,SUB,TOWER[6:])
    g.extend((33,v,u) for u,v in zip(a,b))
    g.extend(reversed(r));g.extend(reversed(n));g.extend(reversed(cv))

def scale_inverse_stage():
    p=word(0)
    fl=[(17,q) for q in p]
    control_xor(fl,p,(FLAG,),1,ANC)
    fl.extend((17,q) for q in p)
    g=list(fl);g.append((17,FLAG))  # nonzero p flag
    for j in range(1,70):
        x=word(j)
        q=[];xor_inv(q,x,INV)
        g.extend(q);prod(g,p,INV,TEMP,I12,I12);g.extend(reversed(q))
        g.append((33,FLAG,TEMP[0]))
        g.append((17,FLAG))
        g.extend((49,FLAG,u,v) for u,v in zip(x,TEMP))
        # FLAG now p==0. Temporarily add 1 to TEMP only when p!=0.
        g.append((17,FLAG))
        g.append((33,FLAG,TEMP[0]))
        r=[];xor_inv(r,TEMP,INV)
        g.extend(r);prod(g,p,INV,x,I12,I12);g.extend(reversed(r))
        g.append((33,FLAG,TEMP[0]))
        g.append((17,FLAG))
        g.extend((49,FLAG,u,v) for u,v in zip(TEMP,x))
        g.append((17,FLAG))
        g.extend((34,u,v) for u,v in zip(x,TEMP))
        in_place(g,x,diag_cols(inv(A[j]^A[0])))
    g.append((17,FLAG));g.extend(reversed(fl))
    return g

def kmb_write(path,ops,width):
    by={i:array('I') for i in range(2,10)}
    code=bytes(op[0] for op in ops)
    for op in ops:
        fields={1:(7,),2:(5,6),3:(2,3,4)}[op[0]>>4&3]
        for pk,q in zip(fields,op[1:]):by[pk].append(q)
    header=struct.pack('<16s4I9Q',MAGIC,2,width,0,70,len(ops),len(by[2]),len(by[5]),len(by[7]),0,0,0,0,0)
    def packet(f,i,v):
        f.write(struct.pack('<QQ',i,len(v)));f.write(v)
    with path.open('wb') as f:
        f.write(header)
        for i in range(70):
            name=f'S{i}'.encode();w=array('I',(q|REGMASK for q in word(i)))
            packet(f,0,struct.pack('<II',len(name),len(w))+name+w.tobytes())
        packet(f,1,code)
        for i,v in by.items():packet(f,i,v.tobytes())
        packet(f,10,b'')
        packet(f,11,b'\0'*8)

def parse(path):
    raw=path.read_bytes()
    meta=struct.unpack_from('<16s4I9Q',raw);p=104;col={}
    assert meta[0]==MAGIC and meta[1]==2
    for _ in range(meta[4]):
        pk,n=struct.unpack_from('<QQ',raw,p);assert pk==0;p+=16+n
    for i in range(1,12):
        pk,n=struct.unpack_from('<QQ',raw,p);assert pk==i
        v=raw[p+16:p+16+n];p+=16+n
        if i==1:col[i]=v
        elif 2<=i<=9:
            vs=array('I');vs.frombytes(v);col[i]=iter(vs)
    assert p==len(raw) and len(col[1])==meta[5]
    return meta[2],[(op,*(next(col[pk]) for pk in {1:(7,),2:(5,6),3:(2,3,4)}[op>>4&3])) for op in col[1]]

def sim(ops,q,mask):
    for op in ops:
        match op:
            case 17,t:q[t]^=mask
            case 33,a,b:q[b]^=q[a]
            case 34,a,b:q[a],q[b]=q[b],q[a]
            case 49,a,b,t:q[t]^=q[a]&q[b]
            case _:raise ValueError(op)

def pack(rows,width):
    q=[0]*width
    for i,row in enumerate(rows):
        for j,x in enumerate(row):
            for b in bits(x):q[12*j+b]|=1<<i
    return q

def reference_y(S):
    V=vanish(A)
    U=[0]*70
    for k in range(70):
        for i in range(70-k):U[k]^=mul(V[k+i+1],S[i])
    return [ev(U,a) for a in A]

def project_first(y):
    p=y[0]
    return [p]+[mul(inv(a^A[0]),1^mul(p,inv(x)) if p else x) for a,x in zip(A[1:],y[1:])]

def moments(support,amps):
    S=[0]*70
    for a,b in zip(support,amps):
        for i in range(70):b=mul(a,b);S[i]^=b
    return S

def verify_wb(y,P,w):
    # Interpolate B from d=deg P values; verify all 70 equations.
    ys=[mul(ev(P,a),x) for a,x in zip(A,y)]
    d=len(P)-1
    if not d:assert not any(ys);return
    c=ys[:d];B=[];N=[1]
    for i,x in enumerate(A[:d]):
        t=mul(c[i]^ev(B,x),inv(ev(N,x)))
        B=fold_add(B,[mul(v,t) for v in N])
        N=polmul(N,[x,1])
    assert len(B)<=w and [ev(B,a) for a in A]==ys

def ma(points,ds,gs,ranks=(0,1)):
    # Recursive multiplication of rank-pivot point transforms, not a
    # serialized optimized additive-FFT polynomial product.
    if len(points)==1:
        x=points[0]; d,g=ds[0],gs[0]
        assert d or g
        r,s=ranks
        if d and (not g or r<s):return (([x,1],[]),([g] if g else [],[d])),(r+2,s)
        return (([g],[d] if d else []),([],[x,1])),(r,s+2)
    h=len(points)//2
    L,lr=ma(points[:h],ds[:h],gs[:h],ranks)
    aa=[];bb=[]
    for x,d,g in zip(points[h:],ds[h:],gs[h:]):
        aa.append(mul(ev(L[0][0],x),d)^mul(ev(L[0][1],x),g))
        bb.append(mul(ev(L[1][0],x),d)^mul(ev(L[1][1],x),g))
    R,rs=ma(points[h:],aa,bb,lr)
    return tuple(tuple(fold_add(polmul(R[i][0],L[0][j]),polmul(R[i][1],L[1][j])) for j in range(2)) for i in range(2)),rs

def save_tape(directory,name,ops,width):
    dest=directory/(name+'.kmb');kmb_write(dest,ops,width)
    b=dest.read_bytes()
    return {'name':dest.name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),
            'qubits':width,'x':sum(o[0]==17 for o in ops),'cx':sum(o[0]==33 for o in ops),
            'swap':sum(o[0]==34 for o in ops),'paid_ccx':sum(o[0]==49 for o in ops),'ops':len(ops)}

def main():
    pa=argparse.ArgumentParser();pa.add_argument('--out',default='artifacts')
    args=pa.parse_args();p=Path(args.out);p.mkdir(parents=True,exist_ok=True)
    raw=raw_net();stage=scale_inverse_stage()
    Arec=save_tape(p,'wb_eval_840q',raw,QBASE)
    Brec=save_tape(p,'wb_eval_and_first_rank_step_887q',raw+stage,QNONLIN)
    Crec=save_tape(p,'wb_eval_and_first_rank_step_inverse_887q',list(reversed(raw+stage)),QNONLIN)
    width,net=parse(p/Brec['name']);width2,back=parse(p/Crec['name'])
    assert width==width2==QNONLIN and net==raw+stage and back==list(reversed(net))
    # Binary linear equality on a complete basis, including reverse gate order.
    base=[[0]*70 for _ in range(840)]
    for i in range(840):base[i][i//12]=1<<(i%12)
    basis_expected=pack([reference_y(s) for s in base],QBASE)
    x=pack(base,QBASE);sim(parse(p/Arec['name'])[1],x,(1<<len(base))-1);assert x==basis_expected
    rng=random.Random(0xFEED70)
    ys=[];ss=[]
    for w in range(36):
        forced=min(w,2)
        for i in range(4):
            support=rng.sample([a for a in range(1,4096) if a not in A],w-forced)+rng.sample(list(A),forced)
            amps=[rng.randrange(1,4096) for _ in support]
            S=moments(support,amps);y=reference_y(S);P=vanish(support)
            verify_wb(y,P,w)
            T,rs=ma(A,y,[1]*70)
            dest=T[0] if rs[0]<rs[1] else T[1]
            v=inv(dest[0][-1])
            assert [mul(z,v) for z in dest[0]]==P
            assert len(dest[1])<=w and all(ev(dest[1],a)==mul(ev(dest[0],a),z) for a,z in zip(A,y))
            ss.append(S);ys.append(y)
    # Ensure singular first-step cases on arbitrary legal linear coordinates.
    # These arbitrary samples are circuit arithmetic fixtures, not bounded-weight decodes.
    ys_extra=[[p]+[rng.randrange(4096) if i%3 else 0 for i in range(69)] for p in [0,1,2,4095]*3]
    V=vanish(A)
    Vp=tuple(v if i%2==0 else 0 for i,v in enumerate(V[1:]))
    sx=[moments(A,[mul(x,inv(mul(ev(Vp,a),a))) for x,a in zip(y,A)]) for y in ys_extra]
    assert [reference_y(x) for x in sx]==ys_extra
    ys+=ys_extra;ss+=sx
    q=pack(ss,QNONLIN);expect=pack([project_first(y) for y in ys],QNONLIN)
    mask=(1<<len(ss))-1;z=list(q)
    sim(net,z,mask);assert z==expect
    sim(back,z,mask);assert z==q
    # Exhaustive GF(64)-tower inverse gate component (zero extension included).
    iv=[];xor_inv(iv,word(0),word(1));src=[[i] for i in range(4096)]
    xx=pack(src,QNONLIN);sim(iv,xx,(1<<4096)-1)
    assert xx==pack([[i,inv(i)] for i in range(4096)],QNONLIN)
    rec={'tests':{'linear_basis':840,'bounded_weight_ma_and_gate_cases':144,
        'first_step_special_inputs':12,'inverse_field_exhaustive':4096,
        'forward_errors':0,'reverse_errors':0,'official_shots':0,
        'native_shots':0},'tapes':[Arec,Brec,Crec],
        'warning':'one rank-pivot update, not a full decoder or a score'}
    (p/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps(rec,indent=2))
if __name__=='__main__':main()
