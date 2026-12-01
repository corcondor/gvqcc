#!/usr/bin/env python3
"""Whole-suffix observability screen. Actual KMB, sampled InvSqrt histories,
exact legal paired ANGLE states and independent HMR phase coefficients.
Not the official verifier; no accepted modification or score gain.
"""
import argparse,collections,hashlib,json,random,time
from pathlib import Path
import numpy as np
from build_deferred import read,sha
from full_domain import run,to_mask

def rankbasis(values):
    b={}
    for v in values:
        while v:
            k=v.bit_length()-1
            if k not in b:
                b[k]=v
                break
            v^=b[k]
    return b

def residual(v,b):
    while v:
        k=v.bit_length()-1
        if k not in b:return v
        v^=b[k]
    return 0

def record(rows,q,bits,F,seed,chem):
    b=[0]*bits;stack=[F];rec=[];states={};phase=0;ep=0;rot=[];occ=collections.Counter()
    for i,(op,w,m,c,ang) in enumerate(rows):
        t=op&127;g=stack[-1] if c is None else stack[-1]&b[c]
        v=tuple(q[j] for j in w);coin=0
        if t==49:states[i]=q[:]
        if op==129:stack.append(g)
        elif op==1:stack.pop()
        elif t==17:q[w[0]]^=g
        elif t==33:q[w[1]]^=g&v[0]
        elif t==49:q[w[2]]^=g&v[0]&v[1]
        elif t in (34,50):
            e=g&(v[-2]^v[-1])
            if t==50:e&=v[0]
            q[w[-2]]^=e;q[w[-1]]^=e
        elif t==80:
            occ[m]+=1
            if chem:
                assert m==0 and g==F and not phase
                phase=v[0];ep+=1
            else:
                coin=random.Random((seed<<40)+(m<<16)+occ[m]).getrandbits(F.bit_length())&g
                phase^=coin&v[0]
            q[w[0]]&=~g;b[m]=(b[m]&~g)|coin
        elif t==64:b[m]&=~g
        elif t==65:b[m]|=g
        elif t==66:b[m]^=g
        elif t==19:rot.append(g&v[0])
        elif t in (0,16,32,48):
            p=F if chem and c is not None and ep else g
            for x in v:p&=x
            phase^=p
        else:raise ValueError(op)
        rec.append((t,w,g,v,coin,c))
    if chem:assert not phase
    return rec,states,q,phase,rot

def care(rec,start,n,F,chem):
    t,w,g,v,coin,c=rec[start];d=[0]*n;d[w[2]]=g;phase=0;rot=0;phase_care=0
    for t,w,g,v,coin,c in rec[start+1:]:
        if t==49:
            a,b,z=w;d[z]^=g&((v[0]&d[b])^(v[1]&d[a])^(d[a]&d[b]))
        elif t==33:d[w[1]]^=g&d[w[0]]
        elif t==34:
            a,b=w;e=g&(d[a]^d[b]);d[a]^=e;d[b]^=e
        elif t==50:
            a,b,z=w;e=g&((v[0]&(d[b]^d[z]))^(d[a]&(v[1]^v[2]))^(d[a]&(d[b]^d[z])));d[b]^=e;d[z]^=e
        elif t==80:
            if chem:phase_care|=phase;phase=d[w[0]]
            else:phase^=coin&d[w[0]]
            d[w[0]]&=~g
        elif t in (16,32,48):
            u=F;z=F
            for j,a in enumerate(w):u&=v[j];z&=v[j]^d[a]
            e=u^z
            if chem:
                if c is None:phase_care|=e
                else:phase^=e
            else:phase^=g&e
        elif t==19:rot|=g&d[w[0]]
        if not any(d):break
    data=0
    for v in d:data|=v
    return data,phase|phase_care,rot

def audit(rec,states,n,F,chem):
    stats=collections.Counter()
    for i,q in states.items():
        _,w,g,v,_,_=rec[i];a,b,z=w;p=v[0]&v[1];data,phase,rot=care(rec,i,n,F,chem);O=data|phase|rot
        stats['ccx']+=1;stats['active_lanes']+=g.bit_count();stats['dont_care_lanes']+=(g&~O).bit_count()
        stats['all_care']+=g==O;stats['no_care']+=not O
        for name,mask in [('strict',O),('data_only',data)]:
            B=rankbasis([mask]+[x&mask for j,x in enumerate(q) if j!=z])
            if g and not residual(p&mask,B):stats[name]+=1
    return dict(stats)

def inv(path):
    raw=path.read_bytes();assert sha(raw)=='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
    h,_,rows=read(raw);N=8192;seed=394;F=(1<<N)-1;rng=np.random.default_rng(seed)
    xs=np.concatenate([np.arange(1,N//8+1,dtype=np.uint32),rng.integers(1,3133453,N-N//8,dtype=np.uint32)])
    q=[to_mask((xs>>i)&1) for i in range(22)]+[0]*14
    rec,states,end,phase,rot=record(rows,q[:],h[3],F,seed,False);assert end==q
    stats=audit(rec,states,36,F,False);assert stats['ccx']==1703 and not stats.get('strict',0)
    return dict(scope='8192 sampled input/HMR histories, not universal',sha256=sha(raw),stats=stats)

def chemistry(folder):
    N=1219;F0=(1<<N)-1;F=F0|(F0<<N)
    A=[sum(1<<i for i in range(N) if i>>j&1) for j in range(11)]
    words=np.load(folder/'submission.npz')['angle_words'];assert words.shape==(N,75)
    E=[[0]*35]+[[sum(1<<i for i in range(N) if int(words[i,k*5+j])>>b&1)
                 for j in range(5) for b in range(7)] for k in range(15)]
    pins=json.loads(Path(__file__).with_name('stream_care_pins.json').read_text())
    result={}
    for k in range(15):
        name=f'angle_k_{k}.kmb';raw=(folder/name).read_bytes();assert sha(raw)==pins[name];h,_,rows=read(raw)
        q=[a|(a<<N) for a in A]+[a|(b<<N) for a,b in zip(E[k],E[k+1])]+[0]*82
        want=q[:11]+[b|(a<<N) for a,b in zip(E[k],E[k+1])]+[0]*82
        rec,states,end,phase,rot=record(rows,q[:],1,F,0,True);assert end==want and phase==0
        stats=audit(rec,states,128,F,True);assert stats['all_care']==stats['ccx'] and not stats.get('strict',0)
        result[name]=stats
    assert sum(r['ccx'] for r in result.values())==3262
    return dict(scope='2438 paired legal states and all HMR outcomes via independent coefficients',npz_sha256=sha((folder/'submission.npz').read_bytes()),banks=result)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--invsqrt',type=Path);p.add_argument('--chemistry',type=Path);p.add_argument('--receipt',type=Path,default=Path('stream_care_receipt.json'));a=p.parse_args();report={}
    if a.invsqrt:report['invsqrt']=inv(a.invsqrt)
    if a.chemistry:report['chemistry']=chemistry(a.chemistry)
    assert report
    a.receipt.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
