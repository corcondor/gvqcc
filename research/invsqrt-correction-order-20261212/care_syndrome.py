#!/usr/bin/env python3
"""Collapse affine conjunctions by indexing exact care-input syndromes once.

A codimension-one relaxation accepts syndrome 0 and one nonzero vector s.
Two clause relaxations cancel iff their care footprints are equal. No
enumeration over all legal x per candidate is needed.
"""
from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
from math import isqrt
import json
import numpy as np
from evaluate import add,phase,km,replay,unpack,N
from upstream.emit import parent_lines
from shared_equality import eqmask,quot,emit

def syndrome(q, b):
    f=np.zeros(len(q),np.uint32)
    for i,(v,inv) in enumerate(b):
        f|=((np.bitwise_count(q & np.uint64(v)) & 1)^np.uint8(1^inv)).astype(np.uint32)<<i
    return f

def index(q,b):
    s=syndrome(q,b)
    ii=np.argsort(s,kind='stable')
    s=s[ii]
    keys,st,counts=np.unique(s,return_index=True,return_counts=True)
    # Total footprint length equals number of care rows, even though the
    # number of potential directions can be exponential in codimension.
    return {int(k):ii[a:a+c].astype('<u4').tobytes() for k,a,c in zip(keys,st,counts) if int(k)!=0}

def drop(b, s):
    p=(s&-s).bit_length()-1
    assert 0<=p<len(b)
    a,c=b[p]
    return [(v^a, inv^c^1) if s>>j&1 else (v,inv) for j,(v,inv) in enumerate(b) if j!=p]

def scan(q, blocks):
    W=[index(q,b) for b in blocks]
    singles=[]
    for i,(b,w) in enumerate(zip(blocks,W)):
        universe=(1<<len(b))-1
        if len(w)==universe:continue
        # Find all missing directions, never scan legal inputs for them.
        missing=sorted(set(range(1,universe+1))-w.keys(),key=lambda s:(s.bit_count(),s))
        # One representative sufficient for greedy optimization; count all.
        singles.append((i,missing[0],len(missing),len(w),universe))
    pairs=[]
    for i in range(len(W)):
        fp={s:v for v,s in W[i].items()}
        for j in range(i+1,len(W)):
            for t,v in W[j].items():
                if v in fp:pairs.append((i,fp[v],j,t,len(v)//4))
    return singles,pairs

def load_inputs(parent,ref,margin):
    assert sha256(parent.read_bytes()).hexdigest() == 'f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4'
    assert sha256(ref.read_bytes()).hexdigest() == '38532eefea5d8f8b74a7418c7b0d2b09bbe605efc49db848721152c8de67521b'
    p=parent_lines(parent)
    old,_,cut=replay(p,{11529})
    qq=cut[11529]
    e=(unpack(qq[25])==unpack(qq[31]))
    roots=[isqrt((1<<130)//x) for x in range(1,N+1)]
    goal=np.fromiter((((v+1)//2)%(1<<64) for v in roots),np.uint64,count=N)
    tol=np.fromiter((v>>25 for v in roots),np.int64,count=N)
    del roots
    state,ang=phase(str(km.Circuit.from_file(str(ref))).splitlines())
    tick=lambda:tol-np.abs((state[0]+(state[1]>>63)-goal).view(np.int64))
    original=tick(); assert original.min()==1318992
    a=[d for d in ang if d[3]==18 and 11663<=d[0]<13440]
    assert len(a)==1
    _,angle,selector,_=a[0]
    prev=next(v for n,w,v,q in old if n==11529)
    add(state,-angle,selector);add(state,angle,prev); slack0=tick()
    add(state,-angle,prev);add(state,angle,((1<<N)-1)^prev);slack1=tick()
    assert np.all((slack0>=margin)|(slack1>=margin))
    care=(np.minimum(slack0,slack1)<margin)&e
    q=np.zeros(int(care.sum()),np.uint64)
    all_eq=np.zeros(int(e.sum()),np.uint64)
    for j,v in enumerate(qq):
        b=unpack(v).astype(np.uint64)
        q|=b[care]<<j
        all_eq|=b[e]<<j
    return q,all_eq,sum((slack0<margin)&e),sum((slack1<margin)&e)

def main(args):
    p=json.loads(args.plan.read_text())
    blocks=[quot(b) for b in p['blocks']]
    q,eq,mandatory,banned=load_inputs(args.parent,args.ref,args.margin)
    def xor(z,B):
        f=np.zeros(len(z),bool)
        for b in B:f^=syndrome(z,b)==0
        return f
    x=xor(q,blocks);old=xor(eq,blocks);rows=[]
    for it in range(20):
        S,P=scan(q,blocks)
        info=dict(ranks=list(map(len,blocks)),single_quotients=S,paired_quotients=P[:100],paired_total=len(P))
        rows.append(info);print(it,info['ranks'],S,'pairs',len(P),flush=True)
        if args.physical and any(len(b)<9 for b in blocks):break
        eligible=[p for p in P if min(len(blocks[p[0]]),len(blocks[p[2]]))>(8 if args.physical else 2)]
        single=[s for s in S if len(blocks[s[0]])>(8 if args.physical else 2)]
        if eligible:
            i,s,j,t,_=max(eligible,key=lambda x:len(blocks[x[0]])+len(blocks[x[2]]))
            blocks[i]=drop(blocks[i],s);blocks[j]=drop(blocks[j],t)
        elif single:
            i,s,*_=max(single,key=lambda x:len(blocks[x[0]]))
            blocks[i]=drop(blocks[i],s)
        else:break
        assert np.array_equal(x,xor(q,blocks))
    args.out.mkdir(exist_ok=True,parents=True)
    r=dict(margin_ticks=args.margin,required=int(mandatory),forbidden=int(banned),care=int(len(q)),rounds=rows,
           original_flips=int(old.sum()),new_flips=int(xor(eq,blocks).sum()),optional_label_changes=int((old!=xor(eq,blocks)).sum()))
    print(r['original_flips'],r['new_flips'],flush=True)
    if list(map(len,blocks))!=rows[0]['ranks'] and args.physical:
        p['blocks']=[[(eqmask,1)]+b for b in blocks]
        (args.out/'plan.json').write_text(json.dumps(p,indent=2)+'\n')
        r['kmb']=emit(args.parent,p,args.out/'quotient.kmb')
    (args.out/'care.json').write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':
    p=ArgumentParser()
    for n in ('parent','ref','plan','out'):p.add_argument('--'+n,type=Path,required=True)
    p.add_argument('--margin',type=int,default=1318992);p.add_argument('--physical',action='store_true')
    main(p.parse_args())
