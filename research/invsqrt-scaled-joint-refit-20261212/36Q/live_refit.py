#!/usr/bin/env python3
"""Replace one of the weakest eight precision controls, refitting all 33 angles."""
import argparse,hashlib,json
from pathlib import Path
from decimal import Decimal,localcontext
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from trace_kmb import km, replay, rotations, target, N,U
from elide import PIN
S=U*1e-12

def lp(m,r,t):
    n,d=m.shape;M=m.astype(np.float64)
    z=linprog(np.r_[np.zeros(d),-1.],np.r_[np.c_[M,np.ones(n)],np.c_[-M,np.ones(n)]],
              np.r_[t-r,t+r],bounds=[(None,None)]*(d+1),method='highs-ds')
    assert z.success,z.message
    return z

def write_variant(lines,rs,om,pos,wire,w,dst):
    def zdec(f):
        with localcontext() as c:c.prec=170;return str(Decimal(f.numerator)/Decimal(f.denominator))
    kept=[v for j,v in enumerate(rs) if j!=om]
    shift={k:Fraction(int(x),U//2) for x,(_,k,_) in zip(w,kept)}
    rows=[]
    for i,l in enumerate(lines):
        if i==pos:rows.append(f'Z_POW q{wire} {zdec(Fraction(int(w[-1]),U//2))}')
        if i==rs[om][1]:continue
        if i in shift:
            a,b,c=l.split();l=f'{a} {b} {zdec(Fraction(c)+shift[i])}'
        rows.append(l)
    nc=km.Circuit('\n'.join(rows)+'\n');nc.to_file(dst,format='kmb')
    return nc

def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(a.parent));ls=str(c).splitlines()
    rs=rotations(ls); sites={v[1] for v in rs}
    zero,_,on,_=replay(c,ls,N,-1,sites,set())
    T,Tol=target(N); B=np.stack([on[j] for _,j,_ in rs],axis=1)
    w=np.array([round(f*(U//2)) for f,_,_ in rs],np.int64)
    total=zero.copy()
    for i,v in enumerate(w):total+=B[:,i].astype(np.uint64)*np.uint64(int(v)%U)
    parent_err=(total-T).view(np.int64); M=int((Tol-np.abs(parent_err)).min())
    rng=np.random.default_rng(631)
    initial=np.unique(np.r_[np.arange(0,N,5107),np.argpartition(Tol-np.abs(parent_err),450)[:450],np.arange(1,600)])
    prep=[]; I=initial.copy()
    for om in range(a.drops):
        r=parent_err-B[:,om]*w[om]
        bk=np.delete(B,om,axis=1)
        idx=initial.copy()
        t=Tol/S;rf=r/S
        for k in range(22):
            zz=lp(bk[idx],rf[idx],t[idx])
            adj=np.rint(zz.x[:-1]*S).astype(np.int64)
            err=r.copy()
            for j,v in enumerate(adj):err+=bk[:,j]*v
            sl=Tol-np.abs(err)
            if sl.min()>=zz.x[-1]*S-100:break
            idx=np.union1d(idx,np.argpartition(sl,150)[:150])
        # Recompute dual on the identical final panel.
        zz=lp(bk[idx],rf[idx],t[idx]); dd=zz.ineqlin.marginals[:len(idx)]-zz.ineqlin.marginals[len(idx):]
        I=np.union1d(I,idx)
        prep.append((idx,dd.tolist(),float(zz.x[-1])))
    print('joint panel',len(I),flush=True)
    pat={}; cuts=0
    def trace(i,q,stack):
        nonlocal cuts
        if len(stack)!=1:return
        cuts+=1
        for j,x in enumerate(q):
            k=x.tobytes()
            if k not in pat:pat[k]=(i,j)
    replay(c,ls,len(I),-1,[],set(),xs=I+1,callback=trace)
    mat=np.unpackbits(np.array([np.frombuffer(k,np.uint8) for k in pat]),axis=1,count=len(I),bitorder='little').astype(np.float32)
    sites2=list(pat.values())
    a.out.mkdir(parents=True,exist_ok=True)
    out=dict(parent=PIN,inputs=N,parent_margin_ticks=M,panel_rows=len(I),eligible_cuts=cuts,distinct_signatures=len(pat),rows=[])
    def save():(a.out/'refit.json').write_text(json.dumps(out,indent=2)+'\n')
    save();print('cuts and signatures',cuts,len(pat),flush=True)
    for om,(idx,d,zz) in enumerate(prep):
        base=parent_err-B[:,om]*w[om]
        D=np.delete(B,om,axis=1)
        # Dual-ranked plus random & stratified coverage, not exhaustive LP.
        k=np.searchsorted(I,idx);v=np.array(d)
        score=np.abs(mat[:,k]@v.astype(np.float32))
        groups={}
        for rr,j in enumerate(np.argsort(-score)):
            b=sites2[j][0]//1024
            if len(groups.setdefault(b,[]))<3:groups[b].append(j)
        js=np.unique(np.r_[np.argsort(-score)[:a.shortlist],rng.choice(len(mat),100,replace=False),*[g for g in groups.values()]])
        ans=[]
        for j in js:
            z=lp(np.c_[D[I],mat[j]],base[I]/S,Tol[I]/S)
            ans.append((float(z.x[-1]),int(j)))
        ans.sort(reverse=True)
        row=dict(omitted=rs[om][1],baseline_without=zz,screened_lp=len(js),best_panel=float(ans[0][0]),top=[list((m,*sites2[j])) for m,j in ans[:20]],full=[])
        out['rows'].append(row)
        candidates=[(m,j) for m,j in ans if m>=M/S-.1][:4]
        selected={sites2[j][0] for m,j in candidates}
        if candidates:
            _,caps,_,_=replay(c,ls,N,-1,[],selected)
            for m,j in candidates:
                cut,q=sites2[j];f=((caps[cut]>>q)&1).astype(np.uint8)
                # Full-integer margin re-evaluation at each iteration.
                use=I.copy()
                for k in range(24):
                    fit=lp(np.c_[D[use],f[use]],base[use]/S,Tol[use]/S)
                    delta=np.rint(fit.x[:-1]*S).astype(np.int64);e=base+f*delta[-1]
                    for col,w0 in enumerate(delta[:-1]):e+=D[:,col]*w0
                    slack=Tol-np.abs(e)
                    if slack.min()>=fit.x[-1]*S-50:break
                    use=np.union1d(use,np.argpartition(slack,150)[:150])
                g=int(slack.min()); rec=dict(cut=cut,wire=q,margin_ticks=g,phase_failures=int((slack<0).sum()),edit=delta.tolist())
                row['full'].append(rec)
                # Do not emit marginal gains smaller than exact phase rounding.
                if g>M+50:
                    fn=a.out/f'live_{om}_{cut}_{q}.kmb'
                    nc=write_variant(ls,rs,om,cut,q,delta,fn)
                    zzls=str(nc).splitlines();fine=len(rotations(zzls))
                    checks={}
                    for seed in (13,503):
                        ns,*_,s0=replay(nc,zzls,N,seed,[],set())
                        errors=(ns-T).view(np.int64);margin=int((Tol-np.abs(errors)).min())
                        checks[seed]=dict(s0,margin=margin,phase_failures=int((np.abs(errors)>Tol).sum()))
                    rec.update(kmb_sha256=hashlib.sha256(fn.read_bytes()).hexdigest(),checks=checks,fine=fine)
        save()
        print('drop',om,'panel',row['best_panel'],'full',[(v['cut'],v['wire'],v['margin_ticks']) for v in row['full']],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--drops',type=int,default=8);p.add_argument('--shortlist',type=int,default=180);main(p.parse_args())
