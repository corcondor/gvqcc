#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Reproduce eight phase-functional fusions. Research only: no mean-paid gain.
Original builder Syed Asad Ali; maoxin123 donor; Elias T.-H. Shieh and team;
Mizero Lucky Gall. Retain upstream merge.py NOTICE and LICENSE.txt.
"""
import argparse, base64, collections, hashlib, json, lzma, random, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'r3262_maoxin36'))
from build_deferred import read,write,reconstruct,sha
from merge import DONOR_B64

SOURCE='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
TARGET='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
PAIRS=[
 ((12819,12851,585),(12886,12918,591)),
 ((21517,21549,1199),(21584,21616,1205)),
 ((22781,22813,1306),(22848,22880,1312)),
 ((22557,22574,1283),(22609,22626,1288)),
 ((23311,23328,1347),(23363,23380,1352)),
 ((24917,24934,1444),(24973,24990,1449)),
 ((25346,25363,1486),(25398,25415,1491)),
 ((25881,25898,1528),(25933,25950,1533))]
MAX=3133452

def fuse(raw):
    assert sha(raw)==SOURCE
    h,regs,rows=read(raw); assert write(h,regs,rows)==raw
    remove=set();insert=collections.defaultdict(list);change={}
    nb=h[3]
    for A,B in PAIRS:
        for a,b,f in (A,B):
            insert[a].append((194,(),nb,f,None))
        remove.update(range(A[0],A[1]))
        for i in range(B[0],B[1]):
            if rows[i][3]==B[2]:change[i]=nb
        nb+=1
    out=[]
    for i,row in enumerate(rows):
        out.extend(insert[i])
        if i not in remove:
            op,q,bit,cond,ang=row
            out.append((op,q,bit,change.get(i,cond),ang))
    h[3]=nb
    d=write(h,regs,out)
    assert len(out)==35306 and sha(d)==TARGET,(len(out),sha(d))
    assert read(d)[2]==out
    return d

def mask(a):
    return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')

def run(rows,xs,seed,nb):
    F=(1<<len(xs))-1; q=[mask((xs>>i)&1) for i in range(22)]+[0]*14
    initial=q[:]; b=[0]*nb; stack=[F]; phase=0; rot=[]; paid=0; occ=collections.Counter()
    for raw,w,m,c,ang in rows:
        k=raw&127; g=stack[-1] if c is None else stack[-1]&b[c]
        if k in (48,49,50):paid+=g.bit_count()
        if raw==129:stack.append(g)
        elif raw==1:stack.pop()
        elif k in (17,33,49):
            for i in w[:-1]:g&=q[i]
            q[w[-1]]^=g
        elif k in (34,50):
            if k==50:g&=q[w[0]]
            a,t=w[-2:];d=g&(q[a]^q[t]);q[a]^=d;q[t]^=d
        elif k==80:
            occ[m]+=1
            coin=random.Random((seed<<40)+(m<<16)+occ[m]).getrandbits(len(xs))
            phase^=g&coin&q[w[0]];q[w[0]]&=~g;b[m]=(b[m]&~g)^(g&coin)
        elif k==64:b[m]&=~g
        elif k==65:b[m]|=g
        elif k==66:b[m]^=g
        elif k==19:rot.append((ang,g&q[w[0]]))
        elif k in (0,16,32,48):
            for i in w:g&=q[i]
            phase^=g
        else:raise ValueError(raw)
    bad=0
    for a,b in zip(q,initial):bad|=a^b
    assert len(stack)==1
    return bad,phase,rot,paid

def test(raw,new,limit):
    h,_,r=read(raw);h2,_,r2=read(new)
    reports=[]
    for seed in (89421,672311):
        S=collections.Counter()
        for a in range(1,limit+1,131072):
            xs=np.arange(a,min(a+131072,limit+1),dtype=np.uint32)
            u=run(r,xs,seed+a,h[3]);v=run(r2,xs,seed+a,h2[3]);delta=0
            for (ang,p),(ang2,q) in zip(u[2],v[2],strict=True):
                assert ang==ang2;delta|=p^q
            S.update(shots=len(xs),base_restore=u[0].bit_count(),new_restore=v[0].bit_count(),
                     phase=(u[1]^v[1]).bit_count(),rotation=delta.bit_count(),
                     base_paid=u[3],new_paid=v[3])
        assert not any(S[k] for k in ('base_restore','new_restore','phase','rotation'))
        assert S['base_paid']==S['new_paid']
        reports.append(dict(S,seed=seed))
    return reports

def main():
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path);p.add_argument('--output',type=Path,default=Path('joint_phase_fused.kmb'));p.add_argument('--limit',type=int,default=MAX);a=p.parse_args()
    raw=a.source.read_bytes() if a.source else reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True)))
    d=fuse(raw);assert not a.output.exists();a.output.write_bytes(d)
    reports=test(raw,d,a.limit)
    print(json.dumps({'source':sha(raw),'target':sha(d),'width':36,'static_paid':[1764,1753],'ops':[35471,35306],
                      'reports':reports,'official':False,'adopted':False},indent=2))
if __name__=='__main__':main()
