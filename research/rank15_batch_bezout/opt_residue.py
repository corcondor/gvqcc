#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Derived from residue_phase.py and GVQCC #501, preserve upstream LICENSE/NOTICE.
# Run with PYTHONPATH containing norm_residue and norm_direct.
import sys,json
from pathlib import Path
import residue_phase as r
from residue_phase import B,D,NN,IV,LL,Y,FLAG,CTR,COIN,MASK,MON,TEMP,BITS,C,N,E,pw,m,bits,combine,invert_binary_columns,apply_linear,mul6,pow6,DUAL6,DUAL6_G,TOWER_G,MASK_MAT,SQ,NSQ,OPS,DEBT,OMIT,evalsum,make_prep

# GF(64) over GF(4): cubic extension, 4 evaluation points + infinity.
alpha=next(a for a in range(2,64) if mul6(a,a)^a^1==0)
sub=[0,1,alpha,alpha^1]
for eta in range(2,64):
    basis=[1,alpha,eta,mul6(alpha,eta),mul6(eta,eta),mul6(alpha,mul6(eta,eta))]
    try: rows=invert_binary_columns(basis);break
    except ValueError: pass
# The four finite values plus the leading term determine the degree-4 product.
def interp_at(t):
    p=[1];den=1
    for x in sub:
        if x==t:continue
        q=[0]*(len(p)+1)
        for j,v in enumerate(p):q[j]^=mul6(v,x);q[j+1]^=v
        p=q;den=mul6(den,t^x)
    return mul6(combine_poly(p,eta),pow6(den,62))
def combine_poly(p,x):
    a=0
    for v in p[::-1]:a=mul6(a,x)^v
    return a
weights=[interp_at(t) for t in sub]
wi=pow6(eta,4)
for t,v in zip(sub,weights):wi^=mul6(pow6(t,4),v)
weights.append(wi)
T15=[]
for t,v in zip(sub+[None],weights):
    masks=[]
    # express evaluation in GF4 basis, on arbitrary six-bit field input
    for k in range(2):
        mask=0
        for j in range(6):
            z=apply_linear(rows,1<<j)
            coeff=[(z>>(2*i))&3 for i in range(3)]
            vals=[(c&1)^ (alpha if c&2 else 0) for c in coeff]
            ev=vals[2] if t is None else combine_poly(vals,t)
            mask|=((sub.index(ev)>>k)&1)<<j
        masks.append(mask)
    # in GF4, using a0 b0, a1 b1, (a0+a1)(b0+b1).
    for l,w in [(masks[0],1^alpha),(masks[1],1),(masks[0]^masks[1],alpha)]:
        T15.append((l,l,mul6(v,w)))
assert len(T15)==15
for a in range(64):
    for b in range(64):
        val=0
        for l,k,v in T15:
            if (a&l).bit_count()%2 and (b&k).bit_count()%2:val^=v
        assert val==mul6(a,b),(a,b,val,mul6(a,b))
r.T6=T15

# Output-only transpose of original exact inverse tape; IV holds flag*dual(LL).
def inverse_phase(b):
    q=list(range(NN,NN+6))+[None]*6+[None]+list(range(Y,Y+6))
    for idx,(op,ws,c) in enumerate(OPS):
        if idx in OMIT:
            mask=DEBT.get(idx,0)
            if not mask:continue
            t=b.parity(IV,mask)
            if op=='CX':b.g(32,q[ws[0]],t)
            elif op=='CCX':b.g(48,q[ws[0]],q[ws[1]],t)
            else:raise AssertionError(op)
            b.parity(IV,mask)
            continue
        w=[q[i] for i in ws];assert None not in w
        co=None if c is None else COIN+c
        if op=='SWAP':b.swap(*w)
        elif op=='HMR':b.g(80,*w,me=co)
        else:b.g({'X':17,'CX':33,'CCX':49,'Z':16,'CZ':32}[op],*w,c=co)
    b.clearcoins()

# Use six Y wires for both coordinates sequentially; the upper six stay free.
def makeY_half(b,words,half):
    evalsum(b,words,NN)
    b.cond_lin(NN,Y,[row[half*6:half*6+6] for row in MASK_MAT])
    evalsum(b,words,NN)

def ratio(b,pwords,vwords,monic=True):
    evalsum(b,pwords,D,monic);b.permute(D,TOWER_G)
    for a,half in [(D,1),(D+6,0)]:
        makeY_half(b,vwords,half);b.mul6(a,Y,LL);makeY_half(b,vwords,half)
    b.lin(D,NN,SQ);b.lin(D+6,NN,NSQ);b.mul6(D,D+6,NN)
    b.permute(LL,DUAL6_G)
    for j in range(6):b.g(49,FLAG,LL+j,IV+j)
    inverse_phase(b)
    b.hmr6(IV)
    for j in range(6):b.g(32,FLAG,LL+j,c=COIN+j)
    b.clearcoins();b.permute(LL,DUAL6_G,True)
    b.hmr6(NN)
    for a,cols in [(D,SQ),(D+6,NSQ)]:
        for j,v in enumerate(cols):
            for i in bits(v):b.g(16,a+j,c=COIN+i)
    b.mul6(D,D+6,NN,True);b.clearcoins()
    # Keep LL measurement coins across both numerator product erasures.
    b.hmr6(LL)
    for a,half in [(D,1),(D+6,0)]:
        makeY_half(b,vwords,half);b.mul6(a,Y,LL,True);makeY_half(b,vwords,half)
    b.clearcoins();b.permute(D,TOWER_G,True);evalsum(b,pwords,D,monic)

# All 11 root AND nodes are retained in the normally dormant counter and six
# released Y bits. No nonlinear re-computation is needed on the reverse side.
NODES=list(range(CTR,CTR+6))+list(range(Y+6,Y+10))+[FLAG]
assert len(set(NODES))==11

def root(b,words,reverse=False):
    evalsum(b,words,D,True)
    for j in range(12):b.g(17,D+j)
    cur=list(range(D,D+12));nodes=iter(NODES);tree=[]
    while len(cur)>1:
        nxt=[]
        for i in range(0,len(cur)-1,2):
            t=next(nodes);tree.append((cur[i],cur[i+1],t));nxt.append(t)
        if len(cur)%2:nxt.append(cur[-1])
        cur=nxt
    assert cur==[FLAG]
    if not reverse:
        for a,c,t in tree:b.g(49,a,c,t)
    else:
        for a,c,t in reversed(tree):
            b.g(80,t,me=COIN);b.g(32,a,c,c=COIN);b.g(64,me=COIN)
    for j in range(12):b.g(17,D+j)
    evalsum(b,words,D,True)

def make_parts():
    b=B()
    for j in range(C,BITS):b.g(64,me=j)
    scale=B()
    for i in range(1,35):
        seq=r.matrix_gates([m(E[i],1<<j) for j in range(12)])
        scale.permute(12*i,seq);scale.permute(420+12*i,seq)
    normal=B();ps=list(range(0,420,12));vs=list(range(420,840,12))
    root(normal,ps);ratio(normal,ps[1::2],vs);root(normal,ps,True)
    # Retain original Hasse count for x=1, but replace ratio and tensor.
    r.ratio=ratio
    sp=r.special();parts=[b,make_prep(0,1),sp]
    for j in range(1,N):parts.extend((scale,make_prep(j,pw(E[j],35)),normal))
    clear=B()
    for j in range(C,BITS):clear.g(64,me=j)
    parts.extend((scale,clear))
    return parts,dict(normal_paid=normal.paid,normal_ops=len(normal.code),special_paid=sp.paid,special_ops=len(sp.code),scale_ops=len(scale.code),T6_rank=len(T15),inverse_phase_paid=19,retained_root_nodes=11,field_basis=basis,rank15_tensor=T15,full_raw_S=False)

if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    parts,stats=make_parts();print(stats,flush=True)
    rec=r.write(out/'residue_rank15_transpose_889.kmb',parts,stats)
    print(json.dumps(rec),flush=True);(out/'generated.json').write_text(json.dumps(rec,indent=2)+'\n')
