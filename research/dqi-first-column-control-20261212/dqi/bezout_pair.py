"""Classical 70-word Bezout encoding test. Uses the original audit.py implementation.
Run python bezout_pair.py > bezout_pair.json with the official sampler available.
Use --standalone to skip the sampler and use only Python's standard library.
"""
from collections import Counter,defaultdict
from random import Random
from statistics import mean
import json, sys
import audit as a
from audit import m, inverse, add, value, trim, prod, divide, transform, moments, U, C

def mul(f,g):
    out=[0]*max(0,len(f)+len(g)-1)
    for i,t in enumerate(f):
        for j,v in enumerate(g): out[i+j]^=m(t,v)
    return trim(out)

def divrem(f,g,count=False):
    """Long division; count only steps in the reduction A mod D, where D is monic."""
    assert g and g[-1]
    if count: assert g[-1]==1
    v=inverse(g[-1])
    r=f[:]
    q=[0]*max(0,len(f)-len(g)+1)
    times=a.variable if count else lambda x,y,k:m(x,y)
    while len(r)>=len(g):
        i=len(r)-len(g)
        q[i]=z=m(r[-1],v)
        r.pop()
        for j,t in enumerate(g[:-1]): r[i+j]^=times(t,z,'long_division')
        trim(r)
    return trim(q),r

def inverse_mod(c,d):
    if d==[1]: return []
    r0,r1=d,c
    v0,v1=[],[1]
    while r1:
        q,r=divrem(r0,r1)
        r0,r1=r1,r
        v0,v1=v1,add(v0,mul(q,v1))
    assert len(r0)==1
    return [m(t,inverse(r0[0])) for t in v0]

def unpack(words):
    assert len(words)==70
    p=words[:35]+[1]
    padding=next(i for i,t in enumerate(p) if t)
    d=p[padding:]
    c=trim(words[35:])
    assert len(c)<len(d)
    return d,c

def from_pair(words):
    d,c=unpack(words)
    n=inverse_mod(c,d)
    # Expand N(X)/D(X) at infinity to reconstruct all 70 input words.
    w=len(d)-1
    s=[]
    for k in range(70):
        r=n[w-1-k] if 0<=w-1-k<len(n) else 0
        for j in range(1,min(w,k)+1): r^=m(d[w-j],s[k-j])
        s.append(r)
    return d,n,s

def total(): return sum(C.values())-C['inv']

def encode(s):
    """Construct both columns for verification, isolate the cost of each output column."""
    dt,nt,ct=a.decode(s,32)
    f=transform(s,U)
    nodes=[(x,[value(f,x),1]) for x in range(70)]
    C.clear()
    shift=[0,1]
    L=a.solve(nodes[:35],shift,32,False)
    rem=[(x,[a.rowdot(row,x,v) for row in L]) for x,v in nodes[35:]]
    R=a.solve(rem,shift,32,False)
    base=total()
    def entry(i,j):
        return add(a.convolution(R[i][0],L[0][j]),a.convolution(R[i][1],L[1][j]))
    d,aa=entry(0,0),entry(1,0)
    first=total()
    nu=entry(0,1)
    triple=total()
    b=entry(1,1)
    full=total()
    assert dt==d and nt==nu and ct.get('inv',0)==C['inv']
    w=len(d)-1
    assert shift==[w,71-w] and 0<=w<=35
    assert d[-1]==b[-1]==1 and len(b)-1==70-w
    assert len(nu)-1<w and len(aa)-1<=70-w
    assert add(mul(d,b),mul(aa,nu))==U
    n,r0=divrem(add(mul(d,f),nu),U)
    bp,r1=divrem(add(mul(aa,f),b),U)
    assert not r0 and not r1 and n==transform(s,d)
    assert add(mul(d,bp),mul(n,aa))==[1]
    _,c=divrem(aa,d,True)
    reduction=C['long_division']
    if w: assert divrem(mul(n,c),d)[1]==[1]
    else: assert not c and not n
    words=[0]*(35-w)+d[:-1]+c+[0]*(35-len(c))
    assert from_pair(words)==(d,n,s)
    info=dict(top_original=ct['products'],full_matrix=full,top_and_A=triple,
              first_column=first,reduce_A_mod_D=reduction,encoded_first=first+reduction,
              delta_first_vs_top=first+reduction-ct['products'],
              delta_top_and_A_vs_top=triple+reduction-ct['products'],
              inversions=C['inv'],deg_D=w,deg_NU=len(nu)-1,deg_A=len(aa)-1,
              deg_B=len(b)-1,deg_remainder=len(c)-1,deg_ordinary_N=len(n)-1)
    return words,info,nu

def verify(s,xs,es,rows):
    words,info,nu=encode(s)
    d,c=unpack(words)
    assert d==prod(xs)
    for x,e in zip(xs,es):
        der=value(divide(d,x),x)
        assert m(value(c,x),m(der,m(e,x)))==1
    assert nu==a.direct_n(xs,es,d,U)
    rows.append(info)
    return words,nu

def stats(rows):
    return {name:{'mean':mean(x[name] for x in rows),'min':min(x[name] for x in rows),
                  'max':max(x[name] for x in rows)} for name in rows[0]}

def direct():
    groups=defaultdict(list)
    rng=Random(12026671)
    root_checks=0
    for w in range(36):
        for repeat in range(2):
            for label,t in [('all_anchor',w),('none_anchor',0),('partial_anchor',(w+1)//2)]:
                xs=rng.sample(range(1,70),t)+rng.sample(range(70,4096),w-t)
                es=[rng.randrange(1,4096) for x in xs]
                _,nu=verify(moments(xs,es),xs,es,groups[label])
                root_checks+=w
                if label=='all_anchor': assert nu==[]
    panels={}
    for label,xs in [('one_hit',[1]+list(range(70,104))),('all_35_hit',list(range(1,36)))]:
        wa,na=verify(moments(xs,[1]*35),xs,[1]*35,groups['pairs'])
        wb,nb=verify(moments(xs,[2]+[1]*34),xs,[2]+[1]*34,groups['pairs'])
        assert wa[:35]==wb[:35] and na==nb and wa[35:]!=wb[35:]
        panels[label]={'equal_D':True,'equal_NU':True,'R_changed_words':sum(x!=y for x,y in zip(wa[35:],wb[35:])),
                       'R_e1':wa[35:],'R_e2':wb[35:]}
        root_checks+=70
    # Stress a fixed support entirely on the 35 anchors with many amplitudes.
    xs=list(range(1,36))
    codes=set()
    for _ in range(128):
        es=[rng.randrange(1,4096) for _ in xs]
        ww,nu=verify(moments(xs,es),xs,es,groups['stress35'])
        assert not nu
        codes.add(tuple(ww))
        root_checks+=35
    assert len(codes)==128
    return dict(all_checks_passed=True,root_identities=root_checks,weights=list(range(36)),
                tests={k:len(v) for k,v in groups.items()},
                per_weight={str(w):stats([v for key in ('all_anchor','none_anchor','partial_anchor')
                            for v in groups[key] if v['deg_D']==w]) for w in (0,1,17,30,34,35)},
                pairs=panels,unique_codes_fixed_anchors=len(codes),fixed_anchors_stats=stats(groups['stress35']))

def panel():
    import numpy as np
    from official_panel import km,vd,sha
    from mask_kmb import powers_eval,EXA
    spec=vd.ProblemSpecDQI.benchmark_instance()
    tables=vd.FieldTables(km.GF2Field(12))
    assert tables.antilog.tolist()==a.EX[:4095]
    rng=np.random.default_rng(20261212)
    rows=[]
    counts=Counter()
    stats_by_weight=defaultdict(list)
    for block in range(4):
        S,M,Y=vd.sample_shots(spec,tables,rng,256)
        for si,mask,y in zip(S,M,Y):
            s=si.tolist()
            words,info,nu=encode(s)
            d,c=unpack(words)
            roots=EXA[:4095][powers_eval(d,EXA[:4095])==0].tolist()
            assert len(roots)==len(d)-1
            es=[]
            for x in roots:
                z=m(x,m(value(c,x),value(divide(d,x),x)))
                assert z
                es.append(inverse(z))
            assert moments(roots,es)==s
            assert a.direct_n(roots,es,d,U)==nu
            ref=a.phase([int(mask[a.LG[x]]) for x in roots],es)
            counts.update(n=1,anchor_hits=int(any(x<70 for x in roots)),phase_errors=int(ref!=y),
                          det_monic_bezout_pass=1,full_syndrome_restored=1,roots=len(roots))
            rows.append(info)
            stats_by_weight[len(roots)].append(info)
    return dict(checks=counts,seed=20261212,batch=256,verifier_sha256=sha(vd),
                kickmix_sha256=sha(km),arithmetic=stats(rows),
                by_weight={str(k):dict(n=len(v),mean_products=mean(x['encoded_first'] for x in v),
                          mean_reduction=mean(x['reduce_A_mod_D'] for x in v)) for k,v in sorted(stats_by_weight.items())})

if __name__=='__main__':
    out={'scope':'Classical forward GF(4096) encoding only. No gate, qubit, inverse-circuit or competition score claim.',
         'counter':'Omit products with actual 0 or 1, all constants and linear maps. Inversions separate. Verification and recovery excluded.',
         'structured':direct()}
    if '--standalone' not in sys.argv: out['sampled']=panel()
    print(json.dumps(out,indent=2))
