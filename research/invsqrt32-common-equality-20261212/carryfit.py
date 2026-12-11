#!/usr/bin/env python3
"""Joint angle fit for equality-gated one/two-product selectors at live carry seams."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from trace_kmb import km, replay, rotations, target, U, N

PIN="f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"
S=U*1e-12
BREAK=1.02306167194
SEAMS=(10936,10940,10941,10942,10943,10950,10957,10964,10971,10978,10983,11527,11529,11664)

def solve(B,r,t,p=None):
    a=B if p is None else np.column_stack((B,p))
    a=np.asarray(a,dtype=float)
    f=np.zeros(a.shape[1]+1);f[-1]=-1
    d=linprog(f,np.r_[np.c_[a,np.ones(len(r))],np.c_[-a,np.ones(len(r))]],np.r_[t-r,t+r],
              bounds=[(None,None)]*len(f),method='highs-ds')
    if not d.success:raise RuntimeError(d.message)
    return d

def unpack(words,k):return ((words>>np.uint64(k)) & 1).astype(np.uint8)
# Product of optional-polarity wire literals.
def bit(z,i):return unpack(z,abs(i)-1)^int(i<0)
def feature(z,base,eq,a,b,w):
    h=bit(z,a) if not b else bit(z,a)&bit(z,b)
    if w:h^=bit(z,w)
    v=unpack(z,base);e=(unpack(z,25)==unpack(z,31)) if eq else 1
    return v^(e*h)

def candidates():
    # Fit at both sides of carry and later nonidentical states.
    # Gate on equality using the *live* wires at each splice, not an oracle.
    for seam in SEAMS:
        for base in (25,31):
            for j in range(1,37):
                for s in (1,-1):
                    yield (seam,base,1,j*s,0,0)
            J=(1,2,3,5,6,7,9,10,13,14,17,18,19,20,21,22,24,25,26,28,30,31,32,33,34,35,36)
            for j in J:
                for k in J:
                    if j>=k:continue
                    for d,e in ((1,1),(-1,1),(1,-1),(-1,-1)):
                        yield (seam,base,1,j*d,k*e,0)
            # Two nonlinear factors: observed borrow/carry footprint combined
            # with one other live bit, then gated by equality.
            for j,k in ((1,2),(1,33),(2,33),(25,26),(31,32),(26,32),(19,20),(21,22)):
                for w in J:
                    if w in (j,k):continue
                    for d in (1,-1):
                        yield (seam,base,1,j,k,w*d)

def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src));ls=str(c).splitlines(); rs=rotations(ls);sites={v[1] for v in rs}
    bg,_,on,_=replay(c,ls,N,-1,sites,set())
    t,tol=target(N)
    remain=[z[1] for z in rs[2:]]
    B=np.stack([on[j] for j in remain],axis=1)
    old=np.array([round(a*(U//2)) for a,_,_ in rs],np.int64)
    for i,j in enumerate(remain): bg+=B[:,i].astype(np.uint64)*np.uint64(int(old[i+2])%U)
    rr=(bg-t).view(np.int64)
    r=rr/S; tol2=tol/S
    olde=rr+old[0]*on[rs[0][1]]+old[1]*on[rs[1][1]]
    I=np.unique(np.r_[np.arange(0,N,4481),np.argpartition(tol-np.abs(olde),420)[:420],np.arange(1,1024)])
    F=B.astype(np.float32)
    for _ in range(20):
        ans=solve(B[I],r[I],tol2[I])
        err=r+F@ans.x[:-1].astype(np.float32)
        slack=tol2-np.abs(err)
        if slack.min()>ans.x[-1]-.001:break
        bad=np.argpartition(slack,120)[:120];I=np.union1d(I,bad)
    dd=ans.ineqlin.marginals[:len(I)]-ans.ineqlin.marginals[len(I):]
    K=np.flatnonzero(abs(dd)>1e-10)
    _,ww,_,_=replay(c,ls,len(I),-1,[],set(SEAMS),xs=I+1)
    picked={}; attempted=0
    for seam,b,g,a,k,w in candidates():
        assert np.count_nonzero(ww[seam])>0
        z=feature(ww[seam],b,g,a,k,w)
        attempted+=1
        # Canonical complement for this ranking only; emitted function uses its original polarity.
        key=np.packbits(z).tobytes()
        if key in picked:continue
        s=float(abs(dd[K]@z[K]))
        picked[key]=(s,(seam,b,g,a,k,w))
    ranked=sorted(picked.values(),reverse=True)
    # First do the small active LP on all candidates that affect the exact
    # bottleneck, ranked then supplemented with the best of each seam/family.
    select={}
    for item in ranked:
        s,code=item;group=(code[0],bool(code[4]),bool(code[5]))
        if group not in select:select[group]=[]
        if len(select[group])<16:select[group].append(item)
    jobs={p[1]:p[0] for p in ranked[:300]}
    for v in select.values():
        for s,code in v:jobs[code]=s
    print("jobs",attempted,len(picked),len(jobs),"rows",len(I),flush=True)
    vals=[]
    for (seam,*form),d in jobs.items():
        z=feature(ww[seam],*form)
        a=solve(B[I],r[I],tol2[I],z)
        vals.append(dict(code=[seam,*form],panel_upper_margin=float(a.x[-1]),dual_score=d))
    vals.sort(key=lambda a:-a["panel_upper_margin"])
    out.mkdir(exist_ok=True,parents=True)
    data=dict(parent=PIN,seed=-1,full_inputs=N,attempted=attempted,distinct_signatures=len(picked),
              lp_candidates=len(vals),panel_rows=len(I),baseline_margin=float(ans.x[-1]),breakeven=BREAK,
              scope="numeric LP on panel, not exhaustive proof for discarded formulas",top=vals[:40])
    rrpath=out/'carryfit.json'
    rrpath.write_text(json.dumps(data,indent=2))
    print("best panel", vals[:4],flush=True)
    val=vals[:6]
    if val:
        at=set(x['code'][0] for x in val)
        _,full,_,_=replay(c,ls,N,-1,[],at)
        for cand in val:
            se,*form=cand['code']; f=feature(full[se],*form)
            idx=I.copy()
            for itr in range(28):
                af=solve(B[idx],r[idx],tol2[idx],f[idx])
                correction=np.rint(af.x[:-1]*S).astype(np.int64)
                # Independent exact evaluator of the finite-integer angles.
                e=rr.copy()
                for j,v in enumerate(correction[:-1]):e+=B[:,j]*v
                e+=f*correction[-1]
                ss=(tol-np.abs(e))/S
                if ss.min()>af.x[-1]-.001:break
                idx=np.union1d(idx,np.argpartition(ss,180)[:180])
            cand.update(full_min_margin=float(ss.min()),refit_cegis_upper=float(af.x[-1]),phase_failures=int((ss<0).sum()),
                        worst_x=int(ss.argmin()+1),angle_change_ticks=correction.tolist(),cegis_rows=len(idx))
            print('full',cand['code'],cand['full_min_margin'],cand['phase_failures'],flush=True)
            rrpath.write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
