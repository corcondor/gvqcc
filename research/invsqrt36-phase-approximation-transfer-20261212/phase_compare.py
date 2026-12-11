"""Fit approximation angles on the cheaper existing 36Q arithmetic without changing its layout."""
from argparse import ArgumentParser
from pathlib import Path
from fractions import Fraction
from decimal import Decimal,localcontext
from hashlib import sha256
import json,math
import numpy as np
from scipy.optimize import linprog
from trace_kmb import km,replay,target,rotations,U,N

S=2**24
def angle_rows(p):
    c=km.Circuit.from_file(str(p));ls=str(c).splitlines()
    rs=sorted(rotations(ls),key=lambda k:k[1]);sites={i for _,i,_ in rs}
    return c,ls,rs,sites
def capture(p):
    c,L,R,sites=angle_rows(p)
    phase,_,on,s=replay(c,L,N,-1,sites,set())
    w=np.array([round(v*(U//2)) for v,i,q in R],np.int64)
    return c,L,R,w,np.stack([on[i] for _,i,_ in R],axis=1),phase,s
def apply(base,B,a):
    y=base.copy()
    for i,v in enumerate(a):
        if v:y+=B[:,i].astype(np.uint64)*np.uint64(int(v)%U)
    return y
def emit(L,R,delta,f):
    z={i:Fraction(int(q),U//2) for (_,i,_),q in zip(R,delta)}
    assert all(' if ' not in L[i] for i in z)
    ls=[]
    with localcontext() as c:
        c.prec=170
        for i,l in enumerate(L):
            if i in z:
                op,q,a=l.split();v=Fraction(a)+z[i]
                l=f'{op} {q} {Decimal(v.numerator)/Decimal(v.denominator):f}'
            ls.append(l)
    out=km.Circuit('\n'.join(ls)+'\n');out.to_file(f,format='kmb')
    return dict(sha256=sha256(f.read_bytes()).hexdigest(),rotations=len(rotations(str(out).splitlines())),width=out.num_qubits)
def fit(e,B,t):
    idx=np.unique(np.r_[np.arange(0,N,2729),np.argpartition(t-np.abs(e),700)[:700]])
    best=None;rows=[]
    for it in range(35):
        M=B[idx].astype(float);n=len(idx);m=B.shape[1]
        v=linprog(np.r_[np.zeros(m),-1.],A_ub=np.r_[np.c_[M,np.ones(n)],np.c_[-M,np.ones(n)]],
                  b_ub=np.r_[t[idx]-e[idx],t[idx]+e[idx]]/S,bounds=[(None,None)]*(m+1),method='highs-ds')
        assert v.success,v.message
        d=np.rint(v.x[:-1]*S).astype(np.int64);f=e.copy()
        for i,w in enumerate(d):f+=B[:,i]*w
        slack=t-np.abs(f);g=int(slack.min());upper=int(v.x[-1]*S)
        if best is None or g>best[0]:best=g,d,int((slack<0).sum())
        rows.append(dict(n=n,integer_margin=g,lp_upper=upper))
        if g>=upper-60:break
        k=np.argpartition(slack,96)[:96];new=np.union1d(idx,k[slack[k]<upper-30])
        if len(new)==len(idx):break
        idx=new
    return *best,rows
def compare(a):
    a.out.mkdir(exist_ok=True,parents=True)
    C,L,R,w0,B0,z0,s0=capture(a.parent); g,t=target(N)
    p0=apply(z0,B0,w0)
    stats=[]
    for donor in a.donors:
        c,l,r,w,b,z,s=capture(donor)
        native=apply(z,b,w)
        er=(native-g).view(np.int64); h=int((t-np.abs(er)).min())
        same=(b.shape==B0.shape and np.array_equal(b,B0))
        rec=dict(donor=sha256(donor.read_bytes()).hexdigest(),inputs=N,rotations=len(r),width=c.num_qubits,restoration=s,
                 same_controls_as_parent=same,same_background_phase_as_parent=bool(np.array_equal(z,z0)),
                 initial_margin=h,initial_phase_failures=int((np.abs(er)>t).sum()),baseline_phase_diff=int((p0!=native).sum()))
        if same:
            delta=w0-w
            y=apply(z,b,w0)
            gap=t-np.abs((y-g).view(np.int64))
            rec['transplant']=dict(margin=int(gap.min()),failures=int((gap<0).sum()),phase_diff_from_parent=int((y!=p0).sum()),
                   changed_angles=int(np.count_nonzero(delta)))
            if gap.min()>0 and np.any(delta):
                rec['transplant']['artifact']=emit(l,r,delta,a.out/(donor.stem+'-parent-angle.kmb'))
        if len(r)==33 and s['input_restored'] and s['ancilla_clean']:
            m,d,k,history=fit(er,b,t)
            # Quantization only when it yields a distinct fit. Distinguish mixed-radix coefficient grids
            # from any new reversible polynomial implementation.
            digit=[]
            for radix in (2,3,6):
                for power in (1,2,3,4):
                    step=radix**power
                    dd=np.array([round(Fraction(int(x),step))*step for x in d],np.int64)
                    v=apply(native,b,dd);x=t-np.abs((v-g).view(np.int64))
                    digit.append(dict(radix=radix,step_ticks=step,margin=int(x.min()),failures=int((x<0).sum())))
            rec['minimax']=dict(margin=m,violations=k,history=history,delta=d.tolist(),rounded_jitter=digit)
            if m>max(0,h+50):
                rec['minimax']['artifact']=emit(l,r,d,a.out/(donor.stem+'-minimax.kmb'))
        stats.append(rec)
        print(json.dumps(rec)[:1800],flush=True)
        (a.out/'angle_compare.json').write_text(json.dumps(dict(parent=sha256(a.parent.read_bytes()).hexdigest(),
          reference_margin=int((t-np.abs((p0-g).view(np.int64))).min()),rows=stats),indent=2)+'\n')
if __name__=='__main__':
 p=ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('donors',type=Path,nargs='+');p.add_argument('--out',type=Path,required=True);compare(p.parse_args())
