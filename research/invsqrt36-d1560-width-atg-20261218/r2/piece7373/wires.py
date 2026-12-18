import sys, json
import numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
Qa=np.load('Qa.npy'); u=S.unpack
W={q:u(Qa[q]).astype(np.uint8) for q in range(36)}
a,b,c,e,m = W[18],W[7],W[15],W[1],W[14]
idx=(a.astype(np.uint32))|(b.astype(np.uint32)<<1)|(c.astype(np.uint32)<<2)|(e.astype(np.uint32)<<3)|(m.astype(np.uint32)<<4)
cnt=np.bincount(idx,minlength=32); care=[i for i in range(32) if cnt[i]>0]

def anf32(tt):
    t=tt.copy()
    for k in range(5):
        st=1<<k
        for i in range(32):
            if i&st: t[i]^=t[i^st]
    return t
VN=['a','b','c','e','m']
print('--- per-wire: determined by (a,b,c,e,m)?  zero?  constant? ---')
det_wires={}
for q in range(36):
    w=W[q]
    s=np.bincount(idx,weights=w.astype(np.float64),minlength=32)
    determined=all((s[i]==0 or s[i]==cnt[i]) for i in care)
    nz=int(w.sum())
    tag=[]
    if nz==0: tag.append('ZERO')
    elif nz==len(w): tag.append('ONE')
    if determined and nz>0 and nz<len(w):
        tt=np.zeros(32,dtype=np.uint8)
        for i in care: tt[i]= 1 if s[i]>0 else 0
        # minimal degree over care
        A=anf32(tt)
        natdeg=max(bin(i).count('1') for i in range(32) if A[i]) if A.any() else 0
        det_wires[q]=tt
        mons=' ^ '.join((''.join(VN[k] for k in range(5) if (i>>k)&1) or '1') for i in range(32) if A[i])
        tag.append('f(a,b,c,e,m): '+mons+'  [natural deg %d]'%natdeg)
    elif not determined:
        tag.append('NOT a function of (a,b,c,e,m)')
    print(' q%-2d  ones=%8d  %s'%(q,nz,'  '.join(tag)))

# rank of span{1, all 36 planes} over all NX inputs, exactly (random projection free: use exact elimination on 3.13M-bit vectors via packed ints in chunks)
print()
planes=[np.ones(S.NX,dtype=np.uint8)]+[W[q] for q in range(36)]
names=['1']+['q%d'%q for q in range(36)]
# exact GF(2) elimination on full-length vectors using numpy uint64 packing
def packv(v): return np.packbits(v, bitorder='little').view(np.uint64).copy()
rowsP=[packv(np.concatenate([v,np.zeros((-len(v))%64,dtype=np.uint8)])) for v in planes]
basis=[]; piv=[]; dep=[]
def first_one(r):
    nzw=np.flatnonzero(r)
    if len(nzw)==0: return None
    w0=int(nzw[0]); val=int(r[w0]); return w0*64+(val & -val).bit_length()-1
for nm,r in zip(names,rowsP):
    rr=r.copy()
    for p,bv in zip(piv,basis):
        wi,bi=divmod(p,64)
        if (int(rr[wi])>>bi)&1: rr^=bv
    h=first_one(rr)
    if h is None: dep.append(nm)
    else: piv.append(h); basis.append(rr)
print('exact rank of span{1,q0..q35} over all %d inputs = %d  (of 37)'%(S.NX,len(basis)))
print('planes that are in the span of the earlier ones:',dep)
json.dump({str(k):[int(x) for x in v] for k,v in det_wires.items()}, open('det_wires.json','w'))
