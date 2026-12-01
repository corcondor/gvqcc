"""Pre-normalized split factors + H residue. No raw-S bridge."""
from pathlib import Path
import json, struct,hashlib,sys
import build_fused_loan as fused
from joint_stream import make_joint,guard_layout
import build_weighted as bw
import chart_loan as base, transport_leaf as tl, leaf as lf
import root_qrom as rq,root_qrom_anf as anf
from packed_pade_gate_core import Tape
import numpy as np

def append(w,p,root,amp,work,width,clean):
    table=np.full(940,-1,dtype=np.int32)
    table[:12]=root;table[12:24]=amp;table[840:840+len(work)]=work
    avoid=set(root)|set(amp)|set(work)
    avail=[i for i in list(range(840+clean,width))+list(range(840)) if i not in avoid]
    dirty=set()
    for k in range(2,8):
        old=np.frombuffer(p.cols[k],dtype='<u4');dirty.update(int(x) for x in np.unique(old) if 24<=x<840)
    assert len(dirty)<=len(avail)
    for a,b in zip(sorted(dirty),avail): table[a]=b
    used=set(root)|set(amp)|set(work)|set(table[list(dirty)])
    assert len(used)==24+len(work)+len(dirty)
    for k in range(1,10):
        raw=p.cols[k]
        if 2<=k<=7:
            old=np.frombuffer(raw,dtype='<u4');out=table[old];assert np.all(out>=0);w.cols[k].extend(out.astype('<u4').tobytes())
        else: w.cols[k].extend(raw)
    w.stats.update(p.stats)
    return len(dirty)

def normal(i):
    b,c,_,_=[lf.W(4*i+j) for j in range(4)]
    w0,w1,w2,w3=[lf.W(70+j) for j in range(4)]
    t=tl.Macros();t.inverse_add(b,w0,w1,w2,w3)
    t.frob(b,1);t.frob(w0,1);t.scale(w0,c,b,w1);t.frob(b,-1);t.frob(w0,-1)
    for a,d in lf.linops(lf.cols):t.cx(c[a],c[d])
    t.inverse_add(b,w0,w1,w2,w3)
    return t.ops

def madd(w,a,b,z):
    t=Tape();t.madd(a,b,z)
    for g in t.ops:(w.cx if len(g)==2 else w.ccx)(*g)

def build(width,path,guarded=True):
    clean=width-890; assert 1<=clean<=10
    w=rq.Writer();charts=[];anc=list(range(840,840+clean));loan=[48*i+12 for i in range(17)]
    lower=__import__('chart_loan_restricted').original_lower
    paid=lambda:sum(w.stats[k] for k in (49,177,48,176))
    for m in charts:lower(w,m)
    p0=paid();anf.mobius12(w);models={};plan=[];guardbase=tl.B; extra=1280 if guarded else 0
    for idx,n in enumerate((5+clean,17+clean)):
        gb=guardbase+640*idx if guarded else None
        c,p,dirty,plain=make_joint(n,gb)
        if guarded:guard_layout(w,dirty,plain,gb)
        cost=sum(c.stats[g] for g in (49,177,48,176));models[n]=(c,p,cost,len(c.cols[1]))
    def phase(root,amp,work):
        n=len(work)
        c,p,cost,ops=models[n];d=append(w,c,root,amp,work,width,clean);plan.append(dict(scratch=n,paid=cost,dirty=d,split=p['k']))
    for i in range(17):
        b,z,h0,h1=[lf.W(4*i+j) for j in range(4)]
        x=[q for q in loan if q!=z[0]][:12];work=[q for q in loan if q not in x]+anc
        assert not(set(x+work)&set(b+z[1:]+h0+h1))
        base.root_compute(w,b,z,x)
        madd(w,h1,x,h0);phase(x,h0,work)
        for q,r in zip(b,x):w.cx(q,r)
        madd(w,h1,b,h0);phase(x,h0,work)
        madd(w,h1,x,h0)
        for q,r in zip(b,x):w.cx(q,r)
        base.root_clear(w,b,z,x)
    phase(lf.W(68),lf.W(69),loan+anc);anf.mobius12(w,True);p1=paid()
    for m in reversed(charts):lower(w,m,True)
    for k in range(rq.ZERO,tl.B+extra):w.clear(k)
    cols=w.cols;st=w.stats
    for k in range(2,8):assert max(memoryview(cols[k]).cast('I'),default=0)<width
    with open(path,'wb') as f:
        f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'));f.write(struct.pack('<4I9Q',2,width,tl.B+extra,4165,len(cols[1]),*[len(cols[k])//4 for k in (2,5,7,8,9)],0,0,0))
        def pkt(k,b):f.write(struct.pack('<QQ',k,len(b)));f.write(b)
        def reg(name,qs):
            name=name.encode();pkt(0,struct.pack('<II',len(name),len(qs))+name+struct.pack('<'+'I'*len(qs),*qs))
        for i in range(70):reg(f'L{i}',[0x80000000|q for q in lf.W(i)])
        for i in range(4095):reg(f'E{i}',lf.W(i))
        for k,b in cols.items():pkt(k,b)
        pkt(10,b'');pkt(11,bytes(8))
    rec=dict(width=width,ops=len(cols[1]),paid=paid(),CCX=st[49]+st[177],CCZ=st[48],HMR=st[80],normalize=p0,phase=p1-p0,reverse=paid()-p1,models={n:dict(plan=p,cost=cost,ops=ops) for n,(c,p,cost,ops) in models.items()},sha256=hashlib.file_digest(open(path,'rb'),'sha256').hexdigest(),clean_entry_lines=clean,dirty_history_lines=width-840-clean,guarded=guarded,scope='pre-normalized split factors + H residue; no raw-S bridge')
    path.with_suffix('.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
if __name__=='__main__':
    guarded='--unguarded' not in sys.argv
    for width in map(int,[x for x in sys.argv[1:] if not x.startswith('--')] or ['896']):build(width,Path(f'joint_{width}_{int(guarded)}.kmb'),guarded)
