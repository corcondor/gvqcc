#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact baseline #466 and dead-guard transplant from #462; restricted branch-linear rank audit."""
import sys, json, argparse, base64, lzma
from pathlib import Path
from collections import Counter
from itertools import combinations
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'mizero_joint_phase_functional_rank'))
from reproduce import fuse, test, TARGET, read, write, sha, reconstruct, DONOR_B64
OUT='1dea9641abd86406957e345a9d5dfe98355262d5c3425989d2fd56409ccb8a29'
N=36; M=(1<<N)-1; C=1<<N; I=[1<<i for i in range(N)]
def prune(raw):
    assert sha(raw)==TARGET
    h,regs,rows=read(raw)
    assert all(row[2]!=2124 for row in rows)
    out=[]; dropped=[];depth=0
    for i,row in enumerate(rows):
        op,q,bit,cond,ang=row
        if depth:
            dropped.append(i);depth+=(op==129)-(op==1);continue
        if cond==2124:
            dropped.append(i);depth=int(op==129);continue
        out.append(row)
    assert depth==0 and dropped==[11289,11299,11300,11301,21272]
    data=write(h,regs,out)
    assert sha(data)==OUT and len(out)==35301
    assert sum(r[0]&127 in (48,49,50) for r in out)==1751
    assert sum(r[0]&127==49 for r in out)==1691
    return data
def rank(rows):
    b={}
    for x in rows:
        while x:
            j=x.bit_length()-1
            if j in b:x^=b[j]
            else:b[j]=x;break
    return len(b)
def sim(rows,lo,hi,k,l):
    B=[]
    for a,b in [(0,0),(0,1),(1,0),(1,1)]:
        x=I[:];x[k]=a*C;x[l]=b*C;B.append(x)
    p=0
    for t,w,bit,cond,ang in rows[lo:hi]:
        assert cond is None
        if t in (49,50):p+=1
        for x in B:
            if t==17:x[w[0]]^=C
            elif t==33:x[w[1]]^=x[w[0]]
            elif t==34:x[w[0]],x[w[1]]=x[w[1]],x[w[0]]
            else:
                a=x[w[0]];b=x[w[1]] if t==49 else x[w[1]]^x[w[2]]
                if a&M and b&M:
                    if (a&M)==(b&M):f=0 if a!=b else a
                    else:return None
                else:f=b if a==C else a if b==C else 0
                x[w[-1]]^=f
                if t==50:x[w[1]]^=f
    rr=[rank([(x^y)&M for x,y in zip(a,b)]) for a,b in combinations(B,2)]
    return p,rr,max(max(rr),(sum(rr)+3)//4)
def scan(rows):
    ranges=[];start=None
    for i,row in enumerate(rows):
        if row[0] in (17,33,34,49,50):
            if start is None:start=i
        elif start is not None:
            paid=[j for j in range(start,i) if rows[j][0] in (49,50)]
            if len(paid)>=2:ranges.append((start,i,paid))
            start=None
    cnt=Counter();slack=[]
    for lo,hi,ps in ranges:
        ctrls=sorted({k for j in ps for k in rows[j][1][:(2 if rows[j][0]==49 else 1)]})
        for k,l in combinations(ctrls,2):
            cnt['tested']+=1;z=sim(rows,lo,hi,k,l)
            if z is None:continue
            cnt['affine']+=1;p,rr,bound=z
            if bound<p:slack.append([lo,hi,k,l,p,rr,bound])
    return dict(counts=dict(cnt),slack=slack)
def main():
    a=argparse.ArgumentParser();a.add_argument('--source',type=Path);a.add_argument('--limit',type=int,default=3133452);a.add_argument('--output',type=Path,default=Path('joint_pruned.kmb'));a=a.parse_args()
    raw=a.source.read_bytes() if a.source else fuse(reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True))))
    result=prune(raw);a.output.write_bytes(result)
    r=scan(read(raw)[2]);assert r=={'counts':{'tested':2549,'affine':47},'slack':[]},r
    print(json.dumps({'base':TARGET,'candidate':OUT,'branch_rank':r,'paired':test(raw,result,a.limit),'official':False},indent=2))
if __name__=='__main__':main()
