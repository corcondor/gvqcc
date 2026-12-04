"""Search the full transported product code across all body groups using orbital losses."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from history_transport import factors
from donor_screen import packed

def body_code(table,n):
    pivot={}
    code=[]
    mask=(1<<n)-1
    for j,value in enumerate(table):
        check=(value>>n)^(value&mask)
        check=(check<<76)|(value & ((1<<76)-1))
        cert=1<<j
        while check:
            p=check.bit_length()-1
            if p not in pivot:
                pivot[p]=(check,cert,value)
                break
            y,t,v=pivot[p];check^=y;cert^=t;value^=v
        else:
            if value&mask:
                code.append((value&mask,cert))
    return code

def ordered_basis(code,cost):
    n=len(cost)
    order=np.argsort(cost)
    idx=np.asarray(order)
    piv={}
    for s,t in code:
        raw=np.frombuffer(s.to_bytes((n+7)//8,'little'),dtype=np.uint8)
        v=int.from_bytes(np.packbits(np.unpackbits(raw,bitorder='little')[idx],bitorder='little').tobytes(),'little')
        while v:
            k=v.bit_length()-1
            if k not in piv:
                piv[k]=(v,s,t)
                break
            a,b,c=piv[k]
            v^=a;s^=b;t^=c
    return [piv[k][1:] for k in sorted(piv)]

def changes(parent,reference):
    z=dict(np.load(parent/'submission.npz'))
    F=np.load(reference)['F']
    words=z['angle_words'];W=z['W'];D=packed(words[76:],z['tree_edges'])
    D=D.reshape(len(F),*W.shape[:2]).transpose(1,0,2).copy()
    X=D@W
    stack=np.concatenate(list(X),axis=1);R=stack@stack.T-F
    cache=[]
    for x,d in zip(X,D):
        q,r=la.qr(d,mode='economic');e=q@la.solve_triangular(r.T,np.eye(r.shape[0]),lower=True)
        e/=la.norm(e,axis=0)
        beta=x.T@e;t=x@beta
        cache.append((q,e,beta,t,R@t))
    return z,R,cache

def prices(z,R,cache,k,lane,power):
    words=z['angle_words'][76:].copy()
    words[:,5*k+lane:75:5]^=(1<<power)
    changed=packed(words,z['tree_edges']).reshape(len(R),9,127).transpose(1,0,2)
    costs=[]
    for p,(q,e,beta,t,rt) in zip(changed,cache):
        perp=p-q@(q.T@p);r2=np.sum(perp*perp,axis=0);a=np.sum(e*p,axis=0)
        den=r2+a*a
        d=(a*perp-r2*e)/den
        dn=np.sum(d*d,axis=0);dt=np.sum(d*t,axis=0);mag=np.sum(beta*beta,axis=0)
        cost=(4*np.sum(d*rt,axis=0)+2*dn*np.sum(t*t,axis=0)+2*dt*dt+4*mag*dt*dn+mag*mag*dn*dn)
        possible=cost<5e-7
        if np.any(possible):
            part=d[:,possible]
            cost[possible]+=2*mag[possible]*np.sum(part*(R@part),axis=0)
        costs.extend(cost.tolist())
    return np.r_[np.ones(76),costs]

def screen(parent,ref,out,banks,trials):
    z,R,cache=changes(parent,ref);n=len(z['angle_words']);rng=np.random.default_rng(3225)
    summary=[];chosen=[];f0=float(np.sum(R*R))
    for k in banks:
        _,_,tab=factors(parent,k);basis=body_code(tab,n)
        for lane in range(5):
            for p in [0,1]:
                cost=prices(z,R,cache,k,lane,p)
                found={};best=[]
                for trial in range(trials):
                    weights=cost if trial==0 else cost*rng.lognormal(0,0.7 if trial%2 else 1.7,n)
                    candidates=ordered_basis(basis,weights)
                    short=candidates[:14]
                    for i,(s,t) in enumerate(short):
                        opts=[(s,t)]+[(s^u,t^v) for u,v in short[:i]]
                        for a,b in opts:
                            if not a or a in found:continue
                            rows=[];v=a
                            while v:
                                bit=v&-v;rows.append(bit.bit_length()-1);v^=bit
                            score=float(cost[rows].sum())
                            found[a]=score
                            best.append((score,rows,hex(b)))
                best.sort()
                summary.append(dict(bank=k,lane=lane,power=p,tested=len(found),dimension=len(basis),min_approx_mha=1000*np.sqrt(f0+best[0][0]),minimum_support=min(x.bit_count() for x in found)))
                for d,rows,cert in best[:4]:
                    chosen.append(dict(additive_change=d,bank=k,lane=lane,power=p,rows=rows,certificate=cert))
        out.write_text(json.dumps(dict(parent_mha=1000*np.sqrt(f0),summaries=summary,shortlist=sorted(chosen,key=lambda r:r['additive_change'])[:80]),indent=2))
        best=min(chosen,key=lambda r:r['additive_change']);print(k,'basis',len(basis),'best',best,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for n in ('parent','ref','out'):a.add_argument(n,type=Path)
    a.add_argument('--banks',type=int,nargs='+',default=[14,13,12,11,10])
    a.add_argument('--trials',type=int,default=12)
    x=a.parse_args();screen(x.parent,x.ref,x.out,x.banks,x.trials)
