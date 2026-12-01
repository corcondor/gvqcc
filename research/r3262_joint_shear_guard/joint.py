#!/usr/bin/env python3
"""Rank screen on commuting affine-transported quadratic shears.
Exact binary parser and pin check for all 15 chemistry banks; no circuit change.
"""
import json,sys
from collections import Counter
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r3262_maoxin36'))
from build_deferred import read,sha
def bits(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b
def prod(a,b,n):
    z=set()
    for i in bits(a):
        for j in bits(b):
            m=(0 if i==n else 1<<i)|(0 if j==n else 1<<j)
            if m in z:z.remove(m)
            else:z.add(m)
    return {m for m in z if m.bit_count()==2}
def screen(raw,maxgate=10):
    h,_,rows=read(raw);n=h[2];stats=Counter()
    # Only top-level starting cuts and windows; no scopes or non-affine operations.
    depth=0;starts=[]
    for i,row in enumerate(rows):
        op=row[0]
        if op==129:depth+=1
        elif op==1:depth-=1
        elif op&127==49 and depth==0:starts.append(i)
    for start in starts:
        guard=rows[start][3];A=[1<<i for i in range(n)];I=A[:];gs=[];basis={}
        for op,w,bit,cond,ang in rows[start:]:
            k=op&127
            if k==17 and cond in (None,guard):A[w[0]]^=1<<n
            elif k==33 and cond in (None,guard):A[w[1]]^=A[w[0]];I[w[0]]^=I[w[1]]
            elif k==34 and cond in (None,guard):A[w[0]],A[w[1]]=A[w[1]],A[w[0]];I[w[0]],I[w[1]]=I[w[1]],I[w[0]]
            elif k==49 and cond==guard:
                a,b,t=w;f,g,d=A[a],A[b],I[t]
                if any((f&v).bit_count()%2 or (g&v).bit_count()%2 or (u&d).bit_count()%2 or (v0&d).bit_count()%2 for u,v0,v in gs):break
                gs.append((f,g,d));q=prod(f,g,n)
                if len(gs)>1:stats['windows']+=1
                while q and max(q) in basis:q^=basis[max(q)]
                if not q:stats['dependent']+=1;break
                basis[max(q)]=q
                if len(gs)>=maxgate:break
            else:break
    return dict(stats)
if __name__=='__main__':
    pins=json.loads((Path(__file__).resolve().parents[1]/'r3262_maoxin36'/'r3262_exact_pins.json').read_text())['pins']
    for p in map(Path,sys.argv[1:]):
        raw=p.read_bytes()
        want='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87' if p.name=='invsqrt.kmb' else pins['dfthcsos/'+p.name]
        assert sha(raw)==want
        print(p.name,screen(raw))
