"""Universal single-P bound over every 38-of-61 tail in the given ordered template."""
import sys,math,subprocess,json
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'bank0S'))
from select_tail import *
full=fixed+controls(range(33,94))
B=bs(full)
assert len(B)==len(full)==139 and red(B,P)[0]
base=close(full)
Z=close_once(full,base+[P])[len(base)+1:]
assert len(base)==85 and len(Z)==3
result=[]
for i in range(1,1<<len(Z)):
    V=base+[apply(Z,i)]
    while True:
        VV=close_once(full,V)
        if len(VV)==len(V):break
        V=VV
    cols=[red(B,w)[1]>>17 for w in V]
    mat=[sum(((w>>j)&1)<<k for k,w in enumerate(cols)) for j in range(122)]
    assert rank(mat)==len(V)-17
    r=rank(mat[::2]);s=rank(mat[1::2])
    assert r==61
    result.append(dict(mask=i,dim=len(V),first_rank=r,second_rank=s,upper=len(V)-23))
assert max(item["upper"] for item in result)==87
old=fixed+controls(range(56,94))
V=close(old)
oldB=bs(old)
anchors={56+(j-17)//2 for v in V for j in ids(red(oldB,v)[1]) if j>=17}
free=sorted(set(range(33,94))-anchors)
C=close_once(full,V)
support=[red(B,w)[1]>>17 for w in C[len(V):]]
assert len(free)==31 and len(support)==38 and rank(support)==38
lines=[' '.join(str(sum(((w>>((i-33)*2+s))&1)<<j for j,w in enumerate(support)))for s in range(2)) for i in free]
proc=subprocess.run([sys.argv[1]],input='\n'.join(lines)+'\n',capture_output=True,text=True,check=True)
counts={int(k):int(v)for k,v in (l.split() for l in proc.stderr.splitlines())}
assert sum(counts.values())==math.comb(31,8)
pads=[]
for line in proc.stdout.splitlines():
    gap,mask=map(int,line.split())
    pad=[free[j] for j in ids(mask)]
    seq=sorted(anchors)+pad
    W=fixed+controls(seq)
    assert len(close_once(W,V))-len(V)==gap
    init=list(map(lift,D['U81_199']))+[P,lift(D['p2_199']),lift(D['p3_199'])]
    init+=[lift(a&b) for a,b in D['stage3']]
    init+=[low(1<<i) for i in range(7)]
    pads.append(dict(positions=pad,extra_rank=gap,saturation=len(close(W)),prefix_rank=rank(init+controls(sorted(set(free)-set(pad))))))
print(json.dumps(dict(full=len(full),free_closure=len(base),P_quotient=len(Z),one_extra=result,tail_pairs=38,
    available=61,any_tail_upper=87,needed=90,anchor_count=len(anchors),subsets=sum(counts.values()),
    extra_directions=counts,at_least_two=pads),indent=2))
