#!/usr/bin/env python3
"""Generate direct residue donor from the exact PR438 source tree.

Usage: from extracted PR438/repro, python make_direct.py
Then python direct_residue.py 895 900.
The new ABI is (b,c,h0,h1) per pair; h0+h1*x are the weights.
The raw-S connector is not implemented by this generator.
"""
from pathlib import Path
p=Path("build_fused.py")
s=p.read_text()
s=s.replace("def build(width,path):",'''def normal(i):
    b,c,_,_=[base.lf.W(4*i+j) for j in range(4)]
    w0,w1,w2,w3=[base.lf.W(70+j) for j in range(4)]
    t=base.tl.Macros();t.inverse_add(b,w0,w1,w2,w3)
    t.frob(b,1);t.frob(w0,1);t.scale(w0,c,b,w1);t.frob(b,-1);t.frob(w0,-1)
    for a,d in base.lf.linops(base.lf.cols):t.cx(c[a],c[d])
    t.inverse_add(b,w0,w1,w2,w3)
    return t.ops

def madd(w,a,b,z):
    from packed_pade_gate_core import Tape
    t=Tape();t.madd(a,b,z)
    for g in t.ops:(w.cx if len(g)==2 else w.ccx)(*g)

def build(width,path):''')
s=s.replace("charts=[base.chart(i) for i in range(17)]","charts=[normal(i) for i in range(17)]")
s=s.replace("    for m in charts: base.tl.lower(w,m)","    lower=__import__('chart_loan_restricted').original_lower\n    for m in charts: lower(w,m)")
s=s.replace("bw.rknew.dual_mask(w);anf.mobius12(w)","anf.mobius12(w)")
old="""        b,z,ay,ax=[base.lf.W(4*i+j) for j in range(4)]
        x=[q for q in loan if q!=z[0]][:12];work=[q for q in loan if q not in x]+anc
        base.root_compute(w,b,z,x);apply_phase(x,ax,work)
        for q,r in zip(b,x):w.cx(q,r)
        apply_phase(x,ay,work)
        for q,r in zip(b,x):w.cx(q,r)
        base.root_clear(w,b,z,x)
    anf.mobius12(w,True);bw.rknew.dual_mask(w,True);anf.mobius12(w)"""
new="""        b,z,h0,h1=[base.lf.W(4*i+j) for j in range(4)]
        x=[q for q in loan if q!=z[0]][:12];work=[q for q in loan if q not in x]+anc
        assert not(set(x+work)&set(b+z[1:]+h0+h1))
        base.root_compute(w,b,z,x)
        madd(w,h1,x,h0);apply_phase(x,h0,work)
        for q,r in zip(b,x):w.cx(q,r)
        madd(w,h1,b,h0);apply_phase(x,h0,work)
        madd(w,h1,x,h0)
        for q,r in zip(b,x):w.cx(q,r)
        base.root_clear(w,b,z,x)"""
assert s.count(old)==1
s=s.replace(old,new).replace("base.tl.lower(w,m,True)","lower(w,m,True)").replace("weighted_borrowed_","direct_residue_").replace("weighted packed CRT only","quadratic factors + H residue; no raw-S bridge")
Path("direct_residue.py").write_text(s)
v=Path("independent.cpp").read_text()
v=v.replace("void bit(V&v,int l)", "int inverse(int x){assert(x);int r=1;for(int k=4094;k;k>>=1,x=mul(x,x))if(k&1)r=mul(r,x);return r;}\nvoid bit(V&v,int l)")
a="words[4*i+2]=mul(mul(u,v),f^g);words[4*i+3]=mul(u,f)^mul(v,g);"
b="int h1=mul(f^g,inverse(u^v)),h0=f^mul(h1,u);words[4*i+2]=h0;words[4*i+3]=h1;"
assert v.count(a)==1
def seeds(v):
    return v.replace("0x98af0345ULL","0x4384421201ULL").replace("0xca79981aULL","0x4c93001201ULL")
Path("direct_verify.cpp").write_text(seeds(v.replace(a,b)))
Path("paired_old_verify.cpp").write_text(seeds(Path("independent.cpp").read_text()))
