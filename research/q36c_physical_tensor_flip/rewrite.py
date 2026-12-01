# SPDX-License-Identifier: Apache-2.0
"""Exact affine-conjugated rank synthesis on byte-pinned q36c.
All rewrites verified coefficient-wise, preserve every HMR and classical op."""
import sys, subprocess, struct, json, hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36c_temporal_field_projection'))
from build import Tape,sha,PARENT,inds,basis,express,independent,mv,cx,xor
MASK=(1<<901)-1
CONST=1<<900
QMASK=CONST-1
def extract(tape,lo,hi):
    rr=tape.read(lo,hi)
    q=[1<<(j+1) for j in range(900)]
    prod=[]
    for op,a,b,t,bit,c in rr:
        if op==17:q[a]^=1
        elif op==33:q[b]^=q[a]
        elif op==34:q[a],q[b]=q[b],q[a]
        elif op==49:
            if q[a]>>901 or q[b]>>901:return
            prod.append((q[a],q[b]));q[t]^=1<<(900+len(prod))
        else:return
    if len(prod)!=99:return
    A=[x&MASK for x in q];bb=basis(A+[1])
    if len(bb)!=901:return
    aa=[express(a,bb) for a,b in prod];ab=[express(b,bb) for a,b in prod]
    if any(x is None or not x for x in aa+ab):return
    D=[0]*99
    for w,z in enumerate(q):
        for j in inds(z>>901):D[j]|=1<<w
    if not all(D):return
    L=independent(aa);R=independent(ab);O=independent(D)
    if (len(L),len(R),len(O))!=(24,24,24):return
    if len(basis(L+R))!=48:return
    # Necessary and sufficient for the whole rank-one block to commute,
    # including arbitrary initial data and affine constants.
    if any((a&d).bit_count()&1 for a in L+R for d in O):return
    lb,rb,ob=map(basis,(L,R,O))
    terms=tuple(sorted((express(a,lb),express(b,rb),express(d,ob)) for a,b,d in zip(aa,ab,D)))
    assert all(all(z and z<1<<24 for z in t) for t in terms)
    return (lo,hi,L,R,O,terms)
def tensor(terms):
    T=[0]*576
    for a,b,d in terms:
        for i in inds(a):
            for j in inds(b):T[24*i+j]^=d
    return T
def windows(t):
    # Restrict to affine/CCX intervals with no change of guard or HMR.
    # All selected windows are independently validated by extract().
    ops=t.ops
    ccx=np.flatnonzero(ops==49)
    barriers=np.flatnonzero(~np.isin(ops,np.array([17,33,34,49],dtype=np.uint8)))
    groups=np.searchsorted(barriers,ccx)
    cuts=np.r_[0,np.flatnonzero(groups[1:]!=groups[:-1])+1,len(ccx)]
    out=[]
    for i,j in zip(cuts[:-1],cuts[1:]):
        m=j-i
        if m%99 or not m or m>990:continue
        k=groups[i]
        left=int(barriers[k-1])+1 if k else 0
        right=int(barriers[k]) if k<len(barriers) else len(ops)
        # Split at the following CCX, including the intermediate affine
        # transport exactly once. Each output block is still certified.
        for p in range(i,j,99):
            lo=left if p==i else int(ccx[p])
            hi=right if p+99==j else int(ccx[p+99])
            lo=max(lo,int(ccx[p])-4096)
            hi=min(hi,int(ccx[p+98])+4096)
            if hi>lo and hi-lo<=50000:out.append((lo,hi))
    # Include the two known #573 tensor seams, with their exact affine cuts.
    pinned=[(117278019,117282297),(123187327,123191580)]
    out=[x for x in out if not any(x[0]<b and a<x[1] for a,b in pinned)]
    return sorted(set(out+pinned))
def gate(op,a=0,b=0,t=0):return (op,a,b,t,0,0)
def term_gates(a,b,d):
    # Move output direction d to a physical pivot, and synthesize the
    # two affine equations by reversible row reduction. Their conjunction
    # is invariant under row operations on equations with their RHS.
    assert d and not ((a&d).bit_count()&1) and not ((b&d).bit_count()&1)
    t=next(inds(d))
    fan=[cx(t,j) for j in inds(d) if j!=t]
    rows={}
    for x in (a,b):
        rhs=1^int(bool(x&CONST))
        x=x&QMASK&~(1<<t)
        for p,(z,r) in sorted(rows.items()):
            if x>>p&1:x^=z;rhs^=r
        assert x
        p=next(inds(x))
        for j,(z,r) in list(rows.items()):
            if z>>p&1:rows[j]=(z^x,r^rhs)
        rows[p]=(x,rhs)
    assert len(rows)==2 and t not in rows
    frame=[]
    for p,(z,rhs) in sorted(rows.items()):
        for j in inds(z):
            if j!=p:
                assert j not in rows
                frame.append(cx(j,p))
        if rhs==0:frame.append(gate(17,p))
    u,v=sorted(rows)
    return fan+frame+[gate(49,u,v,t)]+frame[::-1]+fan[::-1]
def main():
    src,dst,flipper,work=sys.argv[1:];work=Path(work);assert sha(src)==PARENT
    tape=Tape(src);ws=windows(tape);print('WINDOWS',len(ws),flush=True)
    groups=defaultdict(list);accepted=0
    for lo,hi in ws:
        x=extract(tape,lo,hi)
        if x is None:continue
        groups[x[-1]].append(x);accepted+=1
    print('EXTRACTED',accepted,'unique',len(groups),flush=True)
    selected=sorted(groups.items(),key=lambda kv:(-len(kv[1]),kv[1][0][0]))[:32]
    # Always include pinned windows, even if rare.
    for key,vals in groups.items():
        if any(v[0] in (117278019,123187327) for v in vals) and key not in {k for k,v in selected}:selected.append((key,vals))
    with open(work/'tensors.txt','w') as f:
        for i,(terms,vals) in enumerate(selected):
            print('SHAPE',i,'occurrences',len(vals),'first',vals[0][0],flush=True)
            f.write(f'{i} {len(terms)}\n')
            for a,b,d in terms:f.write(f'{a} {b} {d}\n')
    subprocess.run([flipper,str(work/'tensors.txt'),str(work/'flips.txt'),'1600000'],check=True)
    data=iter(map(int,(work/'flips.txt').read_text().split()));plans={}
    while True:
        try:i=next(data)
        except StopIteration:break
        n=next(data);terms=[tuple(next(data) for _ in range(3)) for j in range(n)]
        assert i not in plans and n<=99 and all(all(z and z<1<<24 for z in t) for t in terms)
        assert tensor(terms)==tensor(selected[i][0]),'exact 576-coefficient check failed'
        plans[i]=terms
    assert len(plans)==len(selected)
    patches=[];saving=0;certificate=[]
    for i,(key,vals) in enumerate(selected):
        p=plans[i]
        if len(p)>=99:continue
        for lo,hi,L,R,O,old in vals:
            rr=tape.read(lo,hi)
            affine=[r for r in rr if r[0]!=49]
            new=affine.copy()
            for a,b,d in p:new+=term_gates(mv(L,a),mv(R,b),mv(O,d))
            assert sum(r[0]==49 for r in new)==len(p)
            if len(new)>150000:continue
            patches.append((lo,hi,new))
            certificate.append({'start':lo,'end':hi,'shape':i,'paid_before':99,'paid_after':len(p),'old_ops':hi-lo,'new_ops':len(new)})
            saving+=99-len(p)
            print('EXACT_REWRITE',lo,hi,99,'->',len(p),'ops',hi-lo,'->',len(new),flush=True)
    patches.sort()
    assert all(a[1]<=b[0] for a,b in zip(patches,patches[1:]))
    newops=len(tape.ops)+sum(len(rr)-(hi-lo) for lo,hi,rr in patches)
    assert newops<499000000
    summary={'original':PARENT,'accepted_windows':accepted,'tested_shapes':len(selected),'static_paid_saved':saving,'new_ops':newops,'patches':certificate}
    if saving:
        tape.write(dst,patches)
        # No new classical bits are required; restore original header.
        with open(dst,'r+b') as f:f.seek(24);f.write(struct.pack('<I',691866))
        summary['candidate']=sha(dst)
        print('EXACT_CANDIDATE',summary['candidate'],'static_paid_saved',saving,'ops',newops,flush=True)
    else:print('NO_EXACT_GAIN',flush=True)
    (work/'summary.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':main()
