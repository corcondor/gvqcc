# SPDX-License-Identifier: Apache-2.0
"""Exact affine-conjugated rank synthesis on byte-pinned q36c.
All rewrites verified coefficient-wise, preserve every HMR and classical op."""
import sys, subprocess, struct, json, hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np
from rewrite import term_gates,linear_gates,rank_quad_reduce
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36c_temporal_field_projection'))
from build import Tape,sha,PARENT,inds,basis,express,independent,mv,cx,xor
MASK=(1<<901)-1
CONST=1<<900
QMASK=CONST-1
def extract(tape,lo,hi,n):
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
    if len(prod)!=n:return
    A=[x&MASK for x in q];bb=basis(A+[1])
    if len(bb)!=901:return
    aa=[express(a,bb) for a,b in prod];ab=[express(b,bb) for a,b in prod]
    if any(x is None or not x for x in aa+ab):return
    D=[0]*n
    for w,z in enumerate(q):
        for j in inds(z>>901):D[j]|=1<<w
    if not all(D):return
    L=independent(aa);R=independent(ab);O=independent(D)
    if max(len(L),len(R),len(O))>32:return
    # Necessary and sufficient for the whole rank-one block to commute,
    # including arbitrary initial data and affine constants.
    if any((a&d).bit_count()&1 for a in L+R for d in O):return
    lb,rb,ob=map(basis,(L,R,O))
    terms=tuple(sorted((express(a,lb),express(b,rb),express(d,ob)) for a,b,d in zip(aa,ab,D)))
    assert all(all(z and z<1<<32 for z in t) for t in terms)
    return (lo,hi,L,R,O,terms)
def tensor(terms):
    T=[0]*1024
    for a,b,d in terms:
        for i in inds(a):
            for j in inds(b):T[32*i+j]^=d
    return T

def group_reduce(terms):
    # A fixed first factor leaves a binary matrix in the other two modes.
    # Replace it by an exact rank factorization, then repeat all modes.
    terms=list(terms)
    while True:
        old=len(terms)
        for axis in range(3):
            b=(axis+1)%3;c=(axis+2)%3
            groups=defaultdict(list)
            for x in terms:groups[x[axis]].append((x[b],x[c]))
            out=[]
            for a,bc in groups.items():
                cols=[0]*32
                for x,y in bc:
                    for j in inds(x):cols[j]^=y
                B=independent([x for x in cols if x]);bb=basis(B)
                forms=[0]*len(B)
                for j,y in enumerate(cols):
                    v=express(y,bb);assert v is not None
                    for i in inds(v):forms[i]|=1<<j
                if len(B)>=len(bc):
                    items=bc
                else:items=list(zip(forms,B))
                for x,y in items:
                    t=[0]*3;t[axis]=a;t[b]=x;t[c]=y;out.append(tuple(t))
            assert tensor(out)==tensor(terms)
            terms=out
        if len(terms)==old:return tuple(sorted(terms))
def main():
    src,dst,flipper,work=sys.argv[1:];work=Path(work);assert sha(src)==PARENT
    tape=Tape(src)
    ws=[tuple(map(int,l.split())) for l in (work/'windows.txt').read_text().splitlines()]
    assert all(x[1]<=y[0] for x,y in zip(ws,ws[1:]))
    groups=defaultdict(list);accepted=covered=0
    for lo,hi,n in ws:
        x=extract(tape,lo,hi,n)
        if x is None:continue
        groups[x[-1]].append(x);accepted+=1;covered+=n
    print('GENERAL_EXTRACTED',accepted,'covered_CCX',covered,'unique',len(groups),flush=True)
    allkeys=list(groups)
    plans={k:group_reduce(k) for k in allkeys}
    # Prioritize physical occurrences, not synthetic tensor count.
    selected=sorted([k for k in allkeys if len(plans[k])>=2],key=lambda k:(-len(k)*len(groups[k]),groups[k][0][0]))[:128]
    with open(work/'tensors.txt','w') as f:
        for i,k in enumerate(selected):
            p=plans[k]
            f.write(f'{i} {len(p)}\n')
            for a,b,d in p:f.write(f'{a} {b} {d}\n')
    subprocess.run([flipper,str(work/'tensors.txt'),str(work/'flips.txt'),'200000'],check=True)
    data=iter(map(int,(work/'flips.txt').read_text().split()));seen=set()
    while True:
        try:i=next(data)
        except StopIteration:break
        n=next(data);p=tuple(tuple(next(data) for _ in range(3)) for _ in range(n))
        k=selected[i];assert i not in seen and n<=len(plans[k])
        seen.add(i)
        assert tensor(p)==tensor(k)
        p=group_reduce(p)
        if len(p)<len(plans[k]):plans[k]=p
    assert len(seen)==len(selected)
    patches=[];saving=0;certificate=[];rankwins=0
    for i,k in enumerate(allkeys):
        p=plans[k];assert tensor(p)==tensor(k)
        if len(p)<len(k):rankwins+=1
        for lo,hi,L,R,O,_ in groups[k]:
            # Full independent-input rank can only profit from a shorter tensor.
            shared=len(basis([x&QMASK for x in L+R]))<len(L)+len(R)
            if len(p)>=len(k) and not shared:continue
            affine=[r for r in tape.read(lo,hi) if r[0]!=49]
            new=affine.copy()
            for a,b,d in p:new+=term_gates(mv(L,a),mv(R,b),mv(O,d))
            npaid=sum(r[0]==49 for r in new)
            if shared and len(basis([x&QMASK for x in L+R]))<=48:
                nonlinear,linear=rank_quad_reduce(L,R,O,p)
                alt=affine.copy()
                for a,b,d in nonlinear:alt+=term_gates(a,b,d)
                for a,d in linear:alt+=linear_gates(a,d)
                ap=sum(r[0]==49 for r in alt)
                if (ap,len(alt))<(npaid,len(new)):new,npaid=alt,ap
            if npaid>=len(k) or len(new)>150000:continue
            patches.append((lo,hi,new))
            certificate.append({'start':lo,'end':hi,'shape':i,'paid_before':len(k),'paid_after':npaid,'old_ops':hi-lo,'new_ops':len(new)})
            saving+=len(k)-npaid
            print('GENERAL_REWRITE',lo,hi,len(k),'->',npaid,'ops',hi-lo,'->',len(new),flush=True)
    patches.sort()
    assert all(a[1]<=b[0] for a,b in zip(patches,patches[1:]))
    newops=len(tape.ops)+sum(len(rr)-(hi-lo) for lo,hi,rr in patches)
    assert newops<499000000
    summary={'original':PARENT,'accepted_windows':accepted,'covered_ccx':covered,'tested_shapes':len(allkeys),'randomized_shapes':len(selected),'rankwin_shapes':rankwins,'static_paid_saved':saving,'new_ops':newops,'patches':certificate}
    if saving:
        tape.write(dst,patches)
        with open(dst,'r+b') as f:f.seek(24);f.write(struct.pack('<I',691866))
        summary['candidate']=sha(dst)
        print('GENERAL_CANDIDATE',summary['candidate'],'static_paid_saved',saving,'ops',newops,flush=True)
    else:print('NO_GENERAL_GAIN',flush=True)
    (work/'summary.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':main()
