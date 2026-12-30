"""Paired forward/reverse truth tables. W and D use the 30 non-tag bits."""
from pathlib import Path
from itertools import combinations
import sys
from drop import read,add,reduce2,app,ids,ALL,N
M=(1<<N)-1
def basis(A):
    b={}
    for i,a in enumerate(A):add(b,a,1<<i)
    return b
def kernel(A):
    b={};u=[]
    for i,a in enumerate(A):
        x,m=add(b,a,1<<i)
        if not x:u.append(m)
    return u
def load(folder,k):
    vals,steps,controls,u,lin=read(folder,k)
    orig=vals[12:47]
    w=[v&M for j,v in enumerate(orig) if j%7!=6]
    d=[(v&M)^(v>>N)for j,v in enumerate(orig)if j%7!=6]
    vectors=vals[:12]+[orig[j-1]^orig[j]for j in range(6,35,7)]+vals[47:]
    assert all(v&M==v>>N for v in vectors)
    g=[v&M for v in vectors]
    bg=basis(g)
    assert len(g)==len(bg) and len(basis(d))==30
    assert all(not reduce2(bg,v)[0]for v in d)
    return g,w,d
def pack(A):
    return [sum(((v>>i)&1)<<j for j,v in enumerate(A))for i in range(N)]

def planes():
    # All rank 1/2 maps supported on at most 3 data bits or a single 6-bit word.
    S=set()
    for support in list(combinations(range(30),3))+[range(6*j,6*j+6)for j in range(5)]:
        sub=[sum(1<<i for i in z) for h in range(1,len(support)+1) for z in combinations(support,h)]
        S.update((a,0)for a in sub)
        for x,y in combinations(sub,2):
            a,b,c=sorted([x,y,x^y])
            S.add((a,b))
    return sorted(S,key=lambda t:(bool(t[1]),*t))

def scan(folder,k,S):
    import subprocess
    from collections import Counter
    g,w,d=load(folder,k)
    lines=[f'{len(g)} {len(S)}']
    for x,y,z in zip(pack(w),pack(d),pack(g)):
        lines.append(' '.join(f'{a:x}'for a in [x,y,*[(z<<30)>>(64*j)&((1<<64)-1) for j in range(5)]]))
    lines.extend(f'{a:x} {b:x}' for a,b in S)
    p=subprocess.run([str(Path(__file__).with_name('wordscan').resolve())],input='\n'.join(lines)+'\n',text=True,check=True,capture_output=True)
    results=list(map(int,p.stdout.strip()))
    assert len(results)==len(S)
    def check(a,b):
        rows=M^app(d,a)
        if b:rows&=app(d,b)
        return reduce2(basis([q&rows for q in g]),app(w,a)&rows)[0]==0
    def compute(a,b):
        if not b:
            if len(kernel(d+[x&app(d,a)for x in g]))>2:return 1
            return 2*int(check(a,0))
        return next((i for i,(x,y) in enumerate([(a,b),(b,a),(a^b,a)])if not check(x,y)),3)
    left=[]
    counts=[Counter(),Counter()]
    for i,((a,b),r) in enumerate(zip(S,results)):
        counts[int(b!=0)][r]+=1
        if r==(3 if b else 1) or (not b and r==2):left.append([a,b,r])
        if i%3907==0:
            assert r==compute(a,b)
    return dict(bank=k,dimension=len(g),one=dict(counts[0]),two=dict(counts[1]),survivors=left)

if __name__=='__main__':
    import json
    if not __debug__:raise RuntimeError('enable assertions')
    S=planes()
    out=[]
    for k in range(1,15):
        v=scan(sys.argv[1],k,S)
        print(k,v['one'],v['two'],len(v['survivors']),flush=True)
        out.append(v)
        Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n')
