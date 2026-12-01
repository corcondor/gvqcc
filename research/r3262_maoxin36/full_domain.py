#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Independent full-domain KMB replay, not official Kickmix.
HMR draws coupled by classical target ID, initially all classical bits zero.
Tracks exact 128-bit fixed-point rotations, signs, input and scratch restoration.
Official reference formula from competition verifier: integer isqrt(2^130/x).
"""
import argparse,collections,json,math,random,time
from pathlib import Path
import numpy as np
from build_deferred import read,sha,check
MAX_X=3133452; MASK64=(1<<64)-1
def run(rows,x,hmr,lanes):
    full=(1<<lanes)-1;q=list(x)+[0]*14;b=[0]*2125;phase=0;stack=[full];rot=[];paid=0;hmrs=0;counts=collections.Counter()
    for op,qs,bit,cond,ang in rows:
        k=op&127;g=stack[-1]
        if cond is not None:g &= b[cond]
        if k==1:
            if op==0x81:stack.append(g)
            else:stack.pop()
        elif k==0:phase^=g
        elif k==0x10:phase^=g&q[qs[0]]
        elif k==0x11:q[qs[0]]^=g
        elif k==0x13:rot.append((ang,g&q[qs[0]]))
        elif k==0x20:phase^=g&q[qs[0]]&q[qs[1]]
        elif k==0x21:q[qs[1]]^=g&q[qs[0]]
        elif k==0x22:
            a,c=qs;d=g&(q[a]^q[c]);q[a]^=d;q[c]^=d
        elif k==0x30:phase^=g&q[qs[0]]&q[qs[1]]&q[qs[2]]
        elif k==0x31:q[qs[2]]^=g&q[qs[0]]&q[qs[1]]
        elif k==0x32:
            a,c,d=qs;e=g&q[a]&(q[c]^q[d]);q[c]^=e;q[d]^=e
        elif k==0x50:
            m=hmr[bit]&g;phase^=q[qs[0]]&m;q[qs[0]]&=full^g;b[bit]=(b[bit]&(full^g))|m;hmrs+=g.bit_count()
        elif k==0x40:b[bit]&=full^g
        elif k==0x41:b[bit]|=g
        elif k==0x42:b[bit]^=g
        else:raise ValueError(hex(op))
        if k in (0x30,0x31,0x32):
            n=g.bit_count();paid+=n;counts[hex(k)]+=n
    check(len(stack)==1,'unbalanced conditions')
    return q,phase,rot,paid,hmrs,dict(counts)
def to_mask(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
def from_mask(x,n):return np.unpackbits(np.frombuffer(x.to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little',count=n).astype(np.uint64)
def phase_units(phase,rot,n):
    hi=from_mask(phase,n)<<np.uint64(63);lo=np.zeros(n,dtype=np.uint64)
    for ang,mask in rot:
        v=int.from_bytes(ang,'little');m=from_mask(mask,n);add=m*np.uint64(v&MASK64);newlo=lo+add
        hi += m*np.uint64(v>>64)+(newlo<lo).astype(np.uint64);lo=newlo
    return hi+(lo>=np.uint64(1<<63)).astype(np.uint64)
def reference(xs):
    rs=[math.isqrt((1<<130)//int(x)) for x in xs]
    return np.array([((r+1)>>1)&MASK64 for r in rs],dtype=np.uint64),np.array([r>>25 for r in rs],dtype=np.uint64)
def main():
    p=argparse.ArgumentParser();p.add_argument('old',type=Path);p.add_argument('new',type=Path);p.add_argument('--limit',type=int,default=MAX_X);p.add_argument('--passes',type=int,default=2);p.add_argument('--block',type=int,default=65536);p.add_argument('--receipt',type=Path,default=Path('domain.json'));a=p.parse_args()
    old=a.old.read_bytes();new=a.new.read_bytes();_,_,r0=read(old);_,_,r1=read(new)
    check(sha(old)=='c52e0b946cdd58bff7453e7b5db64c81f59cf7d7f0595263b309f575ef361bbc' and sha(new)=='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87','hash mismatch')
    rng=random.Random(901230);t=time.monotonic();panels=[]
    for passno in range(a.passes):
        summary={'pass':passno,'shots':0,'old_paid':0,'new_paid':0,'phase_diff':0,'state_diff':0,'rotation_diff':0,'input_errors':0,'ancilla_errors':0,'tolerance_errors':0,'worst_error_over_tolerance':0.,'worst_x':None,'min_remaining_units':MASK64}
        for start in range(1,a.limit+1,a.block):
            xs=np.arange(start,min(a.limit+1,start+a.block),dtype=np.uint64);n=len(xs);x=[to_mask((xs>>i)&1) for i in range(22)];m=[rng.getrandbits(n) for _ in range(2125)];u=run(r0,x,m,n);v=run(r1,x,m,n)
            q0,p0,r00,c0,*_=u;q1,p1,r11,c1,*_=v
            state=rest=anc=rot=0
            for i,(z,w) in enumerate(zip(q0,q1)):
                state|=z^w
                if i<22:rest|=w^x[i]
                else:anc|=w
            check(len(r00)==len(r11),'rotation length')
            for (ang0,y),(ang1,z) in zip(r00,r11):
                check(ang0==ang1,'angle mismatch');rot|=y^z
            target,tol=reference(xs);phase=phase_units(p1,r11,n);d=phase-target;err=np.minimum(d,-d);ratio=err.astype(float)/tol.astype(float);wi=int(ratio.argmax());worst=float(ratio[wi])
            summary['shots']+=n;summary['old_paid']+=c0;summary['new_paid']+=c1;summary['phase_diff']+=(p0^p1).bit_count();summary['state_diff']+=state.bit_count();summary['rotation_diff']+=rot.bit_count();summary['input_errors']+=rest.bit_count();summary['ancilla_errors']+=anc.bit_count();summary['tolerance_errors']+=int(np.count_nonzero(err>tol));summary['min_remaining_units']=min(summary['min_remaining_units'],int(np.min(tol.astype(np.int64)-err.astype(np.int64))))
            if worst>summary['worst_error_over_tolerance']:
                summary['worst_error_over_tolerance']=worst;summary['worst_x']=int(xs[wi])
        panels.append(summary);print(json.dumps(summary),flush=True)
    shots=sum(x['shots'] for x in panels);oldpaid=sum(x['old_paid'] for x in panels);newpaid=sum(x['new_paid'] for x in panels);diff={k:sum(p[k] for p in panels) for k in ['phase_diff','state_diff','rotation_diff','input_errors','ancilla_errors','tolerance_errors']};min_remaining=min(x['min_remaining_units'] for x in panels)
    angles=[int.from_bytes(row[4],'little') for row in r1 if row[4] is not None]
    classes=collections.Counter('clifford' if v%(1<<126)==0 else 't' if v%(1<<125)==0 else 'general' for v in angles)
    check(classes=={'general':33,'t':1,'clifford':3},'unexpected rotations')
    check(all(row[0]==0x13 for row in r1 if row[4] is not None),'conditional rotation')
    eps=math.pi*min_remaining/(1<<64)/33 if min_remaining>0 else None
    t_count=1+33*(0.56*math.log2(1/eps)+5.3) if eps else None
    cost=36*(newpaid/shots+t_count/4) if eps else None
    report={'scope':'independent exact fixed-point full-domain replay, not official Kickmix; independent HMR draws per x','source_sha256':sha(old),'target_sha256':sha(new),'limit':a.limit,'passes':a.passes,'shots':shots,'old_mean_paid':oldpaid/shots,'new_mean_paid':newpaid/shots,'saving_mean':(oldpaid-newpaid)/shots,'diff_counts':diff,'min_remaining_units':min_remaining,'cost_estimate':cost,'rotation_classes':dict(classes),'rotation_t_count_estimate':t_count,'seconds':time.monotonic()-t,'panels':panels}
    a.receipt.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
    check(not any(diff.values()),'independent domain check failed')
if __name__=='__main__':main()
