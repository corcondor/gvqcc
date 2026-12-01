#!/usr/bin/env python3
"""Exact c04bf1d0 dead-guard serialization and paired full-domain replay.
Local algebra proof is not a formal proof of the full compiler.
Original builder Syed Asad Ali and contributors: inherited NOTICE and LICENSE.
"""
import argparse, hashlib, json, random, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r3262_maoxin36'))
from build_deferred import read,write,sha
from full_domain import run,to_mask,MAX_X
BASE='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
CAND='2d69e2588538a73403aeaabd087125089648f17bdf42a551acf7463c68211d8c'
def prune(raw):
    assert sha(raw)==BASE
    h,regs,rows=read(raw)
    assert write(h,regs,rows)==raw and h[2]==36 and h[3]==2125
    assert len(regs)==1 and int.from_bytes(regs[0][4:8],'little')==22
    assert regs[0][-88:]==b''.join((0x80000000+i).to_bytes(4,'little') for i in range(22))
    assert all(row[2]!=2124 for row in rows)
    out=[]; dropped=[]; depth=0
    for i,row in enumerate(rows):
        op,q,bit,cond,ang=row
        if depth:
            dropped.append(i); depth+=(op==129)-(op==1); continue
        if cond==2124:
            dropped.append(i); depth=int(op==129); continue
        out.append(row)
    assert depth==0 and dropped==[11289,11299,11300,11301,21302]
    data=write(h,regs,out)
    assert sha(data)==CAND
    assert sum(x[0]&127==49 for x in rows)==1703
    assert sum(x[0]&127==49 for x in out)==1702
    assert sum(x[0]&127 in (48,49,50) for x in rows)==1764
    assert sum(x[0]&127 in (48,49,50) for x in out)==1762
    return data
def main():
    p=argparse.ArgumentParser();p.add_argument('base',type=Path);p.add_argument('out',type=Path);p.add_argument('--limit',type=int,default=MAX_X);p.add_argument('--passes',type=int,default=2);a=p.parse_args()
    raw=a.base.read_bytes();data=prune(raw);a.out.write_bytes(data)
    _,_,r0=read(raw);_,_,r1=read(data);report=[]
    for seed in (11025,41206)[:a.passes]:
        rng=random.Random(seed);total=0;paid=0
        for start in range(1,a.limit+1,65536):
            xs=np.arange(start,min(a.limit+1,start+65536),dtype=np.uint64);n=len(xs)
            x=[to_mask((xs>>j)&1) for j in range(22)]
            m=[rng.getrandbits(n) for _ in range(2125)]
            u=run(r0,x,m,n);v=run(r1,x,m,n)
            assert u[:5]==v[:5] and v[0]==x+[0]*14
            total+=n;paid+=v[3]
        report.append({'seed':seed,'shots':total,'mean_paid':paid/total,'all_state_sign_rotation_paid_equal':True})
    Path('dead_guard_replay.json').write_text(json.dumps({'source':BASE,'candidate':CAND,'replays':report},indent=2)+'\n')
    print(json.dumps(report))
if __name__=='__main__':main()
