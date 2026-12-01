#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Numerical-tolerance-aware phase-only CCX screen on exact #482 integrated KMB.
A necessary condition for a fixed-angle affine replacement; no new candidate
or official score. Inherited Apache-2.0 attribution (Syed Asad Ali, maoxin123,
Elias T.-H. Shieh and team, Mizero Lucky Gall) and NOTICE apply.
"""
import base64,lzma,json,math,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'q36_exact_score_gauge'))
from audit import Run,unpack,mask,read,sha,reconstruct,combined,DONOR_B64,SOURCE,OUT,MAX

def sites(rows):
    ridx={i:j for j,i in enumerate(i for i,o in enumerate(rows) if o[0]&127==19)}
    result=[]
    for i,o in enumerate(rows):
        if o[0]!=49:continue
        a,b,t=o[1];forms=[1<<a,1<<b];rot=[]
        for k in range(i+1,min(i+150,len(rows))):
            op,w,m,c,ang=rows[k];v=op&127
            if t in w:
                if op==80:
                    if rot and all(not(f>>t&1) for f in forms):result.append(dict(gate=i,end=k,target=t,rots=rot,forms=forms,bit=m))
                    break
                if op==19:rot.append(ridx[k])
                elif not(v==17 or (v==33 and w[-1]==t)):break
            if v in (17,33,34):
                if op&128:
                    if any((f>>w[-1])&1 for f in forms):break
                    if v==34 and any((f>>w[0])&1 for f in forms):break
                else:
                    for j,f in enumerate(forms):
                        if v==17 and f>>w[0]&1:forms[j]^=1<<36
                        elif v==33 and f>>w[-1]&1:forms[j]^=1<<w[0]
                        elif v==34 and ((f>>w[0])^(f>>w[1]))&1:forms[j]^=(1<<w[0])|(1<<w[1])
            elif v in (49,50,80):
                changed=w[-2:] if v==50 else w[-1:]
                if any(any(f>>q&1 for q in changed) for f in forms):break
            elif v in (1,64,65,66,0,16,19,32,48):
                if v==1:break
            else:break
    return result

def collect(rows,nb):
    P=[];E=[];T=[];paid=0
    U=(1<<64)-1
    for start in range(1,MAX+1,262144):
        xs=np.arange(start,min(start+262144,MAX+1),dtype=np.uint32);n=len(xs);r=Run(xs,2351+start,nb)
        for o in rows:r.step(o)
        assert not r.restore()
        hi=unpack(r.sign,n)<<np.uint64(63);lo=np.zeros(n,np.uint64);p=np.zeros(n,np.uint64)
        for k,(ang,v) in enumerate(r.rot):
            a=int.from_bytes(ang,'little');z=unpack(v,n);p|=z<<np.uint64(k)
            s=lo+z*np.uint64(a&U);hi+=z*np.uint64(a>>64)+(s<lo).astype(np.uint64);lo=s
        val=hi+(lo>=np.uint64(1<<63)).astype(np.uint64)
        rr=[math.isqrt((1<<130)//int(x)) for x in xs]
        target=np.array([((v+1)>>1)&U for v in rr],np.uint64);tol=np.array([v>>25 for v in rr],np.uint64)
        d=(val-target).view(np.int64);assert np.all(np.abs(d)<=tol)
        P.append(p);E.append(d);T.append(tol.astype(np.int64));paid+=r.paid
    return np.concatenate(P),np.concatenate(E),np.concatenate(T),paid

def main():
    c=reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True)));assert sha(c)==SOURCE
    b=combined(c);assert sha(b)==OUT
    h,_,rows=read(b);P,E,T,paid=collect(rows,h[3]);margin=int((T-abs(E)).min());assert margin==58803256
    S=sites(rows);assert [x['gate'] for x in S]==[10580,10596,10610,10628,10642,10839,10855,10869,10887,10901,10963]
    A=[int.from_bytes(o[4],'little') for o in rows if o[0]&127==19]
    rng=np.random.default_rng(772);ix=np.unique(np.r_[np.arange(8192),np.argpartition(T-abs(E),20000)[:20000],rng.integers(0,MAX,65536)])
    xs=(ix+1).astype(np.uint32);n=len(xs);r=Run(xs,76123,h[3]);points={s['gate']:s for s in S};out=[]
    for i,o in enumerate(rows):
        if i in points:
            s=points[i];j=s['rots'][0];a,b,t=o[1]
            angle=round(((A[j]+(1<<127))%(1<<128)-(1<<127))/2**64)
            altered=E[ix]+angle*(1-2*((P[ix]>>j)&1).astype(np.int64));required=np.flatnonzero(abs(altered)>T[ix]+2)
            R=np.full(n,1<<36,np.uint64)
            for k,q in enumerate(r.q):
                if k!=t:R|=unpack(q,n)<<np.uint64(k)
            R|=unpack(r.q[a]&r.q[b],n)<<np.uint64(37)
            B={};chosen=[];found=None
            for k in required:
                z=int(R[k]);w=1<<len(chosen)
                while (u:=z&((1<<37)-1)):
                    p=u.bit_length()-1
                    if p in B:z^=B[p][0];w^=B[p][1]
                    else:B[p]=(z,w);chosen.append(int(k));break
                else:
                    if z:
                        inds=[q for j,q in enumerate(chosen+[int(k)]) if w>>j&1]
                        found=[dict(x=int(xs[q]),row=int(R[q]),error=int(E[ix[q]]),tolerance=int(T[ix[q]]),flipped_error=int(altered[q])) for q in inds]
                        assert int(np.bitwise_xor.reduce([v['row'] for v in found]))==1<<37
                        break
            assert found is not None
            out.append(dict(gate=i,rotation=s['rots'][0],required=len(required),witness=found))
        r.step(o)
    assert not r.restore()
    assert all(np.array_equal(unpack(v,n),(P[ix]>>k)&1) for k,(_,v) in enumerate(r.rot))
    receipt=dict(source=OUT,domain=MAX,margin=margin,mean_paid=paid/MAX,seed=76123,panel_size=n,witnesses=out,accepted=0,official=False)
    Path('approx_phase_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:receipt[k] for k in ('source','domain','margin','mean_paid','panel_size','accepted')},indent=2))
if __name__=='__main__':main()
