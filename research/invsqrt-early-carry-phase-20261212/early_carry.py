#!/usr/bin/env python3
"""Search new cuts for a physical control replacing two fine rotations."""
import argparse, hashlib, json, math
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
import kickmix as km
from trace_kmb import rotations, replay, target, U, N
S=2**27

def lp(B,r,t,avec=None):
    n,p=B.shape
    obj=np.r_[np.zeros(p),1.]
    A=np.vstack((np.c_[B,-t],np.c_[-B,-t]))
    ans=linprog(obj,A_ub=A,b_ub=np.r_[r,-r],bounds=[(None,None)]*len(obj),method="highs-ds")
    if not ans.success: raise RuntimeError(ans.message)
    return ans

def search(parent,out):
    c=km.Circuit.from_file(str(parent)); lines=str(c).splitlines()
    rr=rotations(lines); sites=[r[1] for r in rr]; ticks=[round(r[0]*(U//2)) for r in rr]
    r0,_,ro,info=replay(c,lines,N,-1,sites,set())
    B=np.vstack([ro[i].astype(bool) for i in sites[2:]]);del ro
    for th,row in zip(ticks[2:], B): r0+=row.astype(np.uint64)*np.uint64(th%U)
    tt,tol=target(N);r=(tt-r0).view(np.int64);del r0
    seedidx=np.unique(np.r_[np.arange(0,N,1536),np.argsort(r/tol)[:256],np.argsort(-r/tol)[:256]])
    # Solve the 31-column problem on growing batches and retain the actual
    # dual support. This support is a screen only; every runner-up gets
    # a stronger LP (all retained rows) and any survivor gets a full replay.
    idx=seedidx
    for _ in range(8):
        fit=lp(B[:,idx].T.astype(float),r[idx]/S,tol[idx]/S)
        est=fit.x[-1]
        e=r.copy()
        for b,d in zip(B,np.rint(fit.x[:-1]*S).astype(np.int64)):e-=b*d
        z=e/tol
        if np.abs(z).max() <= est+2e-7:break
        nx=np.union1d(idx,np.r_[np.argpartition(z,128)[:128],np.argpartition(z,-128)[-128:]])
        if len(nx)==len(idx):break
        idx=nx
    fit=lp(B[:,idx].T.astype(float),r[idx]/S,tol[idx]/S)
    dual=fit.ineqlin.marginals[:len(idx)]-fit.ineqlin.marginals[len(idx):]
    active=np.flatnonzero(abs(dual)>1e-12)
    sample_idx=idx[active]
    cuts_end=max(sites[:2])
    found={}
    counts=dict(cuts=0,gate_changed=0,unique_direct_support=0)
    prev={}
    baseline_group=set()
    anchor=31
    look=[]
    for k in range((len(sample_idx)+7)//8):
        w=dual[active[k*8:k*8+8]]
        look.append([sum(w[b] for b in range(len(w)) if v>>b&1) for v in range(256)])
    def feature(kind,v,w,mask):
        if kind=="xor":return v^w
        if kind=="and":return v&w
        if kind=="andn":return v&~w
        if kind=="nandb":return ~v&w
        if kind=="nor":return ~(v|w)&mask
        raise ValueError(kind)
    def changed(i,q,stack):
        if i not in (10942,10943,10983,11025,11363,11528) or len(stack)!=1:return
        counts["cuts"]+=1
        words=[v.tobytes() for v in q]
        diff=list(range(len(q)))
        prev.update(enumerate(words))
        for a in diff:
            for b in range(len(q)):
                if anchor in (a,b) or a>=b:continue
                a0,b0=sorted((a,b))
                for kind in ("and","andn","nandb","nor"):
                    v=q[anchor]^feature(kind,q[a0],q[b0],stack[0])
                    key=v.tobytes()
                    if key not in found:
                        s=abs(sum(look[k][v] for k,v in enumerate(key)))
                        found[key]=[s,[]]
                    arr=found[key][1]
                    if len(arr)<4:arr.append((i,a0,b0,kind))
                    counts["gate_changed"]+=1
    replay(c,lines,len(sample_idx),-1,[],set(),xs=sample_idx+1,callback=changed)
    counts["unique_direct_support"]=len(found)
    cand=sorted(found.values(),reverse=True)[:128]
    jobs={cut for _,a in cand for cut,q,b,kind in a}
    wanted={}
    for strength,ds in cand:
        for cut,j,k,kind in ds:wanted.setdefault(cut,[]).append((j,k,kind,strength))
    # LP row scan replays all shortlisted candidates, potential different
    # truth rows despite equal compressed dual signature.
    packed={}
    def save(i,q,stack):
        if i in wanted:
            for j,k,kind,s in wanted[i]:
                packed[i,j,k,kind]=(q[anchor]^feature(kind,q[j],q[k],stack[0]),s)
    replay(c,lines,len(idx),-1,[],set(),xs=idx+1,callback=save)
    arr=[]
    uset=set()
    for (cut,j,k,kind),(v,strength) in packed.items():
        key=v.tobytes()
        if key in uset:continue
        uset.add(key)
        xs=np.unpackbits(v,bitorder="little",count=len(idx))
        h=lp(np.c_[B[:,idx].T,xs].astype(float),r[idx]/S,tol[idx]/S)
        arr.append(dict(cut=cut,wire=j,other=k,kind=kind,sampled_minimax=float(h.x[-1]),dual_score=float(strength),coeff=h.x.tolist()))
    arr.sort(key=lambda x:x["sampled_minimax"])
    result=dict(parent=hashlib.sha256(parent.read_bytes()).hexdigest(),**info,
                inputs=N,old_sites=sites[:2],sample_rows=len(idx),dual_rows=len(active),
                baseline31_minimax=float(est),search=counts,screened=len(arr),retained_cut_positions=len(jobs),
                diagnostic_only=True,discovery_seed=-1,candidates=arr[:30])
    out.mkdir(parents=True,exist_ok=True)
    (out/"cut_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print({k:v for k,v in result.items() if k!="candidates"},flush=True)
    print([(x["cut"],x["wire"],x["sampled_minimax"]) for x in arr[:15]],flush=True)
    surviving=[x for x in arr if x["sampled_minimax"] <= 1.0000001]
    for w in surviving[:12]:
        j=w["wire"];cut=w["cut"]
        vals={}
        for seed in (-1,17,31):
            def collect(i,q,stack):
                if i==cut: vals[seed]=np.unpackbits(q[anchor]^feature(w["kind"],q[j],q[w["other"]],stack[0]),bitorder="little",count=N).astype(bool)
            replay(c,lines,N,seed,[],set(),callback=collect)
        tr=np.vstack((B,vals[-1]));ix=idx
        for _ in range(15):
            ft=lp(tr[:,ix].T.astype(float),r[ix]/S,tol[ix]/S)
            dv=np.rint(ft.x[:-1]*S).astype(np.int64);e=r.copy()
            for b,d in zip(tr,dv):e-=b*d
            rat=e/tol
            if abs(rat).max()<=ft.x[-1]+2e-7 or ft.x[-1]>1.001:break
            ni=np.union1d(ix,np.r_[np.argpartition(rat,128)[:128],np.argpartition(rat,-128)[-128:]])
            if len(ni)==len(ix):break
            ix=ni
        w.update(full_failures=int((np.abs(e)>tol).sum()),full_ratio=float(np.abs(rat).max()),
                 min_margin=int((tol-np.abs(e)).min()), wire_diff_across_two_seeds=int((vals[17]!=vals[31]).sum()))
        if w["full_failures"]==0 and w["min_margin"]>32 and j!=anchor and w["other"]!=anchor:
            # Emit direct rotation at the selected cut, preserve all other
            # instructions, then audit the exact serialized circuit.
            from decimal import Decimal,localcontext
            def dm(a):
                with localcontext() as dc:
                    dc.prec=180
                    return str(Decimal(a.numerator)/Decimal(a.denominator))
            adj={i:Fraction(int(v),U//2) for i,v in zip(sites[2:],dv[:-1])}
            new=[]
            for i,l in enumerate(lines):
                if i==cut:
                    k=w["other"]
                    neg=[v for v,flag in ((j,w["kind"] in ("nandb","nor")),(k,w["kind"] in ("andn","nor"))) if flag]
                    box=[f"X q{v}" for v in neg]+[f"CCX q{j} q{k} q{anchor}"]+[f"X q{v}" for v in reversed(neg)]
                    new.extend(box+[f"Z_POW q{anchor} {dm(Fraction(int(dv[-1]),U//2))}"]+box)
                if i in sites[:2]:continue
                if i in adj:
                    z=l.split();z[2]=dm(Fraction(z[2])+adj[i]);l=" ".join(z)
                new.append(l)
            ch=km.Circuit("\n".join(new)+"\n")
            k=out/f"cut-{cut}-{j}.kmb";ch.to_file(k,format="kmb")
            q=km.Circuit.from_file(k)
            w["candidate_sha256"]=hashlib.sha256(k.read_bytes()).hexdigest()
            w["candidate_fine"]=len(rotations(str(q).splitlines()))
            for seed in (-1,17,31):
                p,_,_,z=replay(q,str(q).splitlines(),N,seed,[],set())
                err=(tt-p).view(np.int64)
                w[str(seed)]={**z,"failures":int((np.abs(err)>tol).sum()),
                              "min_margin_ticks":int((tol-np.abs(err)).min())}
        (out/"cut_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
        print(w,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("parent",type=Path)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args();search(a.parent,a.out)

