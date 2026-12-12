"""Global guarded phase equations; original circuit by Syed Asad Ali.
Run from this directory with Python 3.10+. Standard library only.
Parent native_kmb.py is inherited from the pinned research branch.
This is a score-neutral phase-instruction compression, not a paid improvement.
"""
from pathlib import Path
from collections import defaultdict
import hashlib, json, sys
ROOT=Path(__file__).resolve().parent
UP=ROOT.parent/'invsqrt36-conditional-arithmetic-20261212'
sys.path.insert(0,str(UP))
from native_kmb import NativeKMB
BASE=10000
def prod(p,a):
    r=set()
    for m in p:
        for v in a:
            t=[] if not m else [m] if m<BASE else [m//BASE,m%BASE] if m<BASE**2 else [m//BASE**2,m//BASE%BASE,m%BASE]
            if v and v not in t: t.append(v)
            k=0
            for x in sorted(t): k=k*BASE+x
            r.symmetric_difference_update({k})
    return r
def equations(k):
    q=[{i+1} for i in range(k.header[1])]
    epoch=[0]*k.header[2]
    stack=[];groups=defaultdict(list);atom=k.header[1]+1
    def bit(c): return (c&0x7fffffff,epoch[c&0x7fffffff],c>>31)
    def fresh(i):
        nonlocal atom
        assert atom<BASE
        q[i]={atom};atom+=1
    for i,o in enumerate(k.ops):
        code=o.raw&127;w=o.wires;c=o.condition
        g=tuple(sorted(set(stack+([] if c is None else [bit(c)]))))
        if code==1:
            if c is None: stack.pop()
            else: stack.append(bit(c))
            continue
        if code in (0,16,32,48):
            p={0}
            for j in w:p=prod(p,q[j])
            groups[g].append((i,code,p))
            continue
        if o.measurement is not None: epoch[o.measurement]+=1
        if code==17 and not g:q[w[0]]=q[w[0]]^{0}
        elif code==33 and not g:q[w[1]]=q[w[1]]^q[w[0]]
        elif code==34 and not g:q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        elif code in (17,33,49,80):fresh(w[-1])
        elif code in (34,50):fresh(w[-1]);fresh(w[-2])
        elif code not in (19,66):raise ValueError(code)
    removed=[]
    for guard,items in groups.items():
        items.sort(key=lambda x:(x[1]==48,x[0]))
        basis={};sel=0
        for j,(i,code,p) in enumerate(items):
            p=p.copy();t=0;ind=False
            while p:
                pivot=max(p)
                if pivot not in basis:
                    basis[pivot]=(p,t^(1<<j));ind=True;break
                v,s=basis[pivot];p^=v;t^=s
            sel^=(1<<j) if ind else t
        residual=set()
        for j,(i,code,p) in enumerate(items):
            if not (sel>>j&1):
                removed.append(i);residual^=p
        assert not residual,guard
    assert not stack
    return sorted(removed)
def main():
    receipt=json.loads((ROOT/'receipt.json').read_text())
    p=UP/'path36.kmb'
    assert hashlib.sha256(p.read_bytes()).hexdigest()==receipt['parent_sha256']
    k=NativeKMB.read(p);removed=equations(k)
    assert removed==receipt['deleted_ops']
    drop=set(removed);k.ops=[o for i,o in enumerate(k.ops) if i not in drop]
    raw=k.to_bytes()
    assert hashlib.sha256(raw).hexdigest()==receipt['candidate_sha256']
    assert raw==(ROOT/'phase36.kmb').read_bytes()
    print('Exact symbolic guarded phase certificate and KMB byte match:',len(removed),'removed')
if __name__=='__main__':main()
