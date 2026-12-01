#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Research-only causal HMR outcome gauge on the exact public c04bf1d0 tape.
A phase target is compared with measured-value columns under its stable guard.
A fit is not an admissible rewrite until full-domain independent validation.
Original builder Syed Asad Ali; maoxin123; Elias T.-H. Shieh and team.
See inherited NOTICE and LICENSE.
"""
import argparse, base64, json, lzma, random
from pathlib import Path
from build_deferred import read, reconstruct, sha
import merge

TARGET="c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87"
MAX_X=3133452

def trace(rows,x,m,n):
    full=(1<<n)-1
    q=list(x)+[0]*14; b=[0]*2125; stack=[full]
    measured={}; targets={}; phases={}
    for i,(op,qs,bit,cond,ang) in enumerate(rows):
        k=op&127; g=stack[-1]
        if cond is not None:g &= b[cond]
        if k==48:
            targets[i]=(g&q[qs[0]]&q[qs[1]]&q[qs[2]],b[cond] if cond is not None else full,len(stack))
        if k in (0,16,32,48) and cond is not None and len(stack)==1:
            a=g
            for v in qs:a &= q[v]
            phases.setdefault(cond,[]).append((i,a))
        if k==1:
            if op==129:stack.append(g)
            else:stack.pop()
        elif k==17:q[qs[0]] ^= g
        elif k==33:q[qs[1]] ^= g&q[qs[0]]
        elif k==34:
            a,c=qs;d=g&(q[a]^q[c]);q[a]^=d;q[c]^=d
        elif k==49:q[qs[2]] ^= g&q[qs[0]]&q[qs[1]]
        elif k==50:
            a,c,d=qs;v=g&q[a]&(q[c]^q[d]);q[c]^=v;q[d]^=v
        elif k==80:
            measured[i]=(g&q[qs[0]],bit,cond)
            z=m[bit]&g;q[qs[0]] &= full^g;b[bit]=(b[bit]&(full^g))|z
        elif k==64:b[bit] &= full^g
        elif k==65:b[bit] |= g
        elif k==66:b[bit] ^= g
    if len(stack)!=1:raise ValueError("unbalanced stack")
    return targets,measured,phases

def solve(target,columns):
    basis={};indices=[]
    for v,t in columns.items():
        if not v:continue
        c=1<<len(indices)
        while v:
            k=v.bit_length()-1
            if k not in basis:
                basis[k]=(v,c);indices.append(t);break
            w,d=basis[k];v^=w;c^=d
    v=target;c=0
    while v:
        k=v.bit_length()-1
        if k not in basis:return None,len(indices)
        w,d=basis[k];v^=w;c^=d
    return [t for j,t in enumerate(indices) if c>>j&1],len(indices)

def main():
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=Path("history_gauge_screen.json"));a=p.parse_args()
    raw=reconstruct(lzma.decompress(base64.b64decode(merge.DONOR_B64,validate=True)))
    if sha(raw)!=TARGET:raise ValueError("wrong donor")
    _,_,rows=read(raw)
    rng=random.Random(82154)
    xs=list(range(1,4097))*2+[rng.randrange(4097,MAX_X+1) for _ in range(32768)]
    n=len(xs);x=[sum(((v>>j)&1)<<i for i,v in enumerate(xs)) for j in range(22)]
    m=[rng.getrandbits(n) for _ in range(2125)]
    targets,meas,phases=trace(rows,x,m,n);records=[]
    for i,(target,gm,lev) in targets.items():
        guard=rows[i][3];writes=[j for j,r in enumerate(rows) if r[2]==guard]
        if not target or guard is None or lev!=1 or not writes:continue
        start=max(j for j in writes if j<i);stop=min([j for j in writes if j>i]+[len(rows)])
        cols={v&gm:j for j,(v,b,c) in meas.items() if start<j<stop and b!=guard and b!=c and v&gm}
        requests=[("single",[i],target)]
        group=phases.get(guard,[])
        if {j for j,_ in group}=={j for j,r in enumerate(rows) if r[3]==guard}:
            f=0
            for j,v in group:f^=v
            requests.append(("group",[j for j,_ in group],f))
        for mode,removed,t in requests:
            sol,rank=solve(t,cols)
            records.append(dict(index=i,guard=guard,mode=mode,columns=len(cols),rank=rank,solution=sol,removed=removed))
    out=dict(source_sha256=TARGET,training_lanes=n,records=records,scope="screen only; no official full-score claim")
    a.output.write_text(json.dumps(out,indent=2)+"\n");print(json.dumps(out,indent=2))
if __name__=="__main__":main()
