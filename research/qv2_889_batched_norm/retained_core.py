# SPDX-License-Identifier: Apache-2.0
# QV2 source overlay; preserve Matt Liston/Syed Asad Ali upstream NOTICE and LICENSE.
from gf64_restricted import tape
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&64:a^=0x43
    return z

def make_plan(mode, close=False):
    assert mode in ('partial','hybrid','full')
    ls=tape();cut=next(i for i,l in enumerate(ls) if l.startswith('HMR '));split=next(i for i,l in enumerate(ls) if l.startswith('HMR q13 '))
    assert cut==328 and sum(l.startswith('CCX ') for l in ls[:67])==9
    rows=[];nb=0
    def add(op,q=(),m=None):rows.append((op,tuple(q),m))
    def copy(lines):
        nonlocal nb
        off=nb
        for l in lines:
            t=l.split();op=t[0];q=[int(x[1:]) for x in t[1:] if x.startswith('q')]
            m=off+int(t[-1][1:]) if op=='HMR' or 'if' in t else None
            if op=='HMR':nb=max(nb,m+1)
            add(op,q,m)
    if not close:
        copy(ls if mode=='partial' else ls[:split] if mode=='hybrid' else ls[:cut]);return rows
    masks=[]
    for i in range(6,12):masks.append(nb);add('HMR',[i],nb);nb+=1
    if mode=='partial':copy(ls[:67])
    elif mode=='hybrid':copy(ls[51:67])
    adj={i:1<<(i-6) for i in range(6,12)}
    for l in reversed(ls[67:cut]):
        t=l.split();op=t[0];q=[int(x[1:]) for x in t[1:] if x.startswith('q')]
        if op=='CX' and q[0] in adj and q[1] in adj:adj[q[0]]^=adj[q[1]];continue
        if q[-1] in adj:
            assert op in ('X','CX','CCX') and not any(i in adj for i in q[:-1])
            for j,m in enumerate(masks):
                if adj[q[-1]]>>j&1:add({'X':'NEG','CX':'Z','CCX':'CZ'}[op],q[:-1],m)
        else:
            assert op in ('X','CX','SWAP') and not any(i in adj for i in q)
            add(op,q)
    assert all(v==1<<(i-6) for i,v in adj.items())
    copy(ls[cut:]);return rows

def xor_sum(xs):
    v=0
    for x in xs:v^=x
    return v

def field_maps(km):
    f=km.GF2Field(6)
    def power(x,k):
        z=1
        for _ in range(k):z=f.mul(z,x)
        return z
    root=next(x for x in range(2,64) if power(x,6)^x^1==0)
    cols=[power(root,i) for i in range(6)]
    values=[xor_sum(cols[i] for i in range(6) if x>>i&1) for x in range(64)]
    assert len(set(values))==64
    assert all(values[mul(1<<i,1<<j)]==f.mul(values[1<<i],values[1<<j]) for i in range(6) for j in range(6))
    def rows(cs):return [sum(((v>>i)&1)<<j for j,v in enumerate(cs)) for i in range(6)]
    return rows([values.index(1<<i) for i in range(6)]),rows(cols)

def linear(builder,qs,rows):
    a=list(rows);ops=[]
    for i in range(len(a)):
        j=next(j for j in range(i,len(a)) if a[j]>>i&1)
        if i!=j:a[i],a[j]=a[j],a[i];ops.append(('swap',qs[i],qs[j]))
        for j in range(len(a)):
            if j!=i and a[j]>>i&1:a[j]^=a[i];ops.append(('cx',qs[i],qs[j]))
    for op,x,y in reversed(ops):getattr(builder,op)(x,y)

def execute(b,km,rows,qs):
    masks={}
    for op,ws,m in rows:
        w=[qs[i] for i in ws];assert None not in w
        if op=='HMR':
            masks[m]=b.alloc_bits(1);b.hmr(km.array(w),masks[m]);continue
        if m is not None:b.push_condition(masks[m][0])
        getattr(b,op.lower())(*w)
        if m is not None:b.pop_condition()
    for mask in masks.values():b.free(mask)

def open_cache(b,km,n,mode):
    assert len(n)==6
    to,fr=field_maps(km);linear(b,n,to)
    iv=b.alloc_qubits(6);work=b.alloc_qubits(6)
    execute(b,km,make_plan(mode),list(n)+list(iv)+[None]+list(work))
    k={'partial':0,'hybrid':3,'full':6}[mode]
    if k<6:b.free(km.array(list(work)[k:]))
    linear(b,iv,fr)
    return iv,(mode,list(work)[:k],to,fr)

def close_cache(b,km,n,iv,ticket):
    mode,keep,to,fr=ticket
    linear(b,iv,to)
    extra=b.alloc_qubits(6-len(keep)) if len(keep)<6 else []
    work=keep+list(extra)
    execute(b,km,make_plan(mode,True),list(n)+list(iv)+[None]+work)
    b.free(iv);b.free(km.array(work));linear(b,n,fr)
