from drop import ALL,N,add,read,reduce2
import argparse
import json
import subprocess
import itertools
from pathlib import Path
from collections import Counter
from functools import lru_cache

def bits(v):
    while v:
        b=v&-v
        yield b.bit_length()-1
        v^=b

def data(u,mxy,lin,sets):
    rows=(2*N+63)//64
    def chunks(x):
        return [(x>>(64*i))&((1<<64)-1) for i in range(rows)]
    lines=[f'{len(u)} {rows}']
    for j,((a,b),(x,y)) in enumerate(zip(u,mxy)):
        out=sum(((v>>(47+j))&1)<<i for i,v in enumerate(lin[:46]))
        left=list(bits(x>>47));right=list(bits(y>>47))
        lines.append(' '.join(map(str,[out,*chunks(a),*chunks(b),len(left),len(right),*left,*right])))
    lines.append(str(len(sets)))
    lines.extend(' '.join(map(str,[len(s),*s]))for s in sets)
    return '\n'.join(lines)+'\n'

def audit(folder,k,width,exe):
    vals,steps,mxy,u,lin=read(folder,k)
    n=len(steps)
    # A single full-rank minor certifies every restriction retaining those rows.
    samples=[]
    for _ in range(4):
        B={}
        prefix=0
        for m in samples:prefix|=m
        for v in vals:add(B,v&~prefix)
        if len(B)<len(vals):break
        samples.append(sum(1<<(i-1) for i in B))
    assert samples
    @lru_cache(2048)
    def kernel(free):
        B={};K=[]
        for i,v in enumerate(vals):
            r,m=add(B,v&~free,1<<i)
            if not r:K.append(m>>47)
        return K
    families={'pairs': list(itertools.combinations(range(n),2)),
              'windows':[list(range(i,i+width))for i in range(n-width+1)]}
    ret={'bank':k,'products':n,'rank':len(vals),'disjoint_minors':len(samples)}
    for kind,sets in families.items():
        run=subprocess.run([str(exe)],input=data(u,mxy,lin,sets),text=True,check=True,stdout=subprocess.PIPE)
        counts=Counter();issues=[];maxbad=0
        for s,l in zip(sets,run.stdout.splitlines(),strict=True):
            free=sum(x<<(64*i)for i,x in enumerate(map(int,l.split())))&ALL
            num=free.bit_count()
            maxbad=max(num,maxbad)
            if any(not(free&m)for m in samples):counts['minor']+=1;continue
            slot=sum(1<<j for j in s)
            if free==ALL or any(x&slot for x in kernel(free)):
                issues.append(s);counts['undecided']+=1
            else:counts['rank']+=1
        ret[kind]=dict(counts,total=len(sets),max_ambiguous_rows=maxbad,exceptions=issues)
    return ret
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    p.add_argument('--width',type=int,default=8,choices=range(2,19))
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--banks',type=int,nargs='+',default=list(range(15)))
    a=p.parse_args()
    if not __debug__:raise SystemExit('assertions required')
    results=[]
    for k in a.banks:
        r=audit(a.folder,k,a.width,Path(__file__).with_name('influence').resolve())
        results.append(r)
        print(k,r['products'],[(r[f]['total'],len(r[f]['exceptions'])) for f in ['pairs','windows']],flush=True)
        a.out.write_text(json.dumps(dict(width=a.width,results=results),indent=2)+'\n')
