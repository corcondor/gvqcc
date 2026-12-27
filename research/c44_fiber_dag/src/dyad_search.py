"""Choose true within-group transpositions of individual five-word Givens blocks."""
import argparse,json,itertools,sys
from pathlib import Path
import numpy as np
import scipy.linalg as la

def main():
    ap=argparse.ArgumentParser()
    for name in ('parent','verifiers','reference','output'):ap.add_argument('--'+name,type=Path,required=True)
    args=ap.parse_args();sys.path.insert(0,str(args.verifiers))
    from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
    z=dict(np.load(args.parent)); words=z['angle_words'].copy(); coeff=z['W'];F=np.load(args.reference)['F']
    I,J=np.tril_indices(76);weight=np.where(I==J,1.,np.sqrt(2.))
    def atoms(w):
        u=reconstruct_u_vectors(w/64,z['tree_edges'])
        return u[:,I]*u[:,J]*weight
    old=atoms(words);P=old[76:].reshape(9,127,-1).transpose(0,2,1)
    X=P@coeff; E=np.concatenate(X,axis=1)@np.concatenate(X,axis=1).T-F
    base=np.sum(E*E); shortlist=[];tested=0
    for g in range(9):
        begin=76+127*g; end=begin+127
        pairs=np.array([(a,b) for a in range(begin,end) for b in range(a+1,min(end,16*((a>>4)+1)))])
        r,c=pairs.T; wr=coeff[g,r-begin];wc=coeff[g,c-begin]
        t=(X[g]@coeff[g].T).T; grad=t@E
        local=[]
        for k in range(15):
            sl=slice(5*k,5*k+5)
            for start in range(0,len(r),96):
                ix=slice(start,start+96);a=r[ix];b=c[ix];u=words[a].copy();v=words[b].copy()
                u[:,sl],v[:,sl]=words[b,sl],words[a,sl]
                da=atoms(u)-old[a];db=atoms(v)-old[b]; ca=a-begin;cb=b-begin
                linear=4*(np.sum(da*grad[ca],axis=1)+np.sum(db*grad[cb],axis=1))
                # Positive quadratic curvature of the first-order change to the Gram matrix.
                aa=np.sum(da*da,axis=1);bb=np.sum(db*db,axis=1);ab=np.sum(da*db,axis=1)
                curvature=2*(aa*np.sum(t[ca]**2,axis=1)+bb*np.sum(t[cb]**2,axis=1)+2*ab*np.sum(t[ca]*t[cb],axis=1))
                proxy=linear+curvature
                local.extend((float(f),int(aa),int(bb),k)for f,aa,bb in zip(proxy,a,b))
                tested+=len(a)
        for item in sorted(local)[:72]:shortlist.append((g,*item))
    # Compute the true finite Gram change at the current incumbent for each shortlisted transposition.
    def prepare(item):
        g,proxy,a,b,k=item;begin=76+127*g;ids=[a,b];W=coeff[g,np.array(ids)-begin];u=words[ids].copy()
        sl=slice(5*k,5*k+5);u[:,sl]=u[::-1,sl].copy()
        d=(atoms(u)-old[ids]).T;return dict(g=g,a=a,b=b,k=k,coef=W,d=d,u=u)
    L=[prepare(it) for it in shortlist]
    D=np.concatenate([it['d'] for it in L],axis=1);ED=E@D
    for i,it in enumerate(L):it['ed']=ED[:,2*i:2*i+2].copy()
    used=set();cost=0;selected=[];history=[];start_e2=1000*np.sqrt(base)
    while True:
        best=None
        for i,it in enumerate(L):
            g,a,b,k,d,w=it['g'],it['a'],it['b'],it['k'],it['d'],it['coef']
            if a in used or b in used or cost+(1 if k==14 else 2)>68:continue
            t=X[g]@w.T;ed=it['ed'];cc=w@w.T;dm=d.T@d;mm=d.T@t;aa=dm@cc
            delta=float(4*np.sum(t*ed)+2*np.sum(cc*(d.T@ed))+2*np.sum(dm*(t.T@t))+2*np.sum(mm*mm.T)+4*np.sum(mm.T*aa)+np.sum(aa*aa.T))
            if delta < -1e-11 and (best is None or delta<best[0]):best=(delta,i)
        if best is None:break
        delta,i=best;it=L[i];g,a,b,k,d,w=it['g'],it['a'],it['b'],it['k'],it['d'],it['coef'];t=X[g]@w.T;cc=w@w.T
        # Low-rank update of the residual applied to every shortlisted perturbation.
        T=t.T@D;dD=d.T@D;inc=t@dD+d@(T+cc@dD)
        for j,other in enumerate(L):other['ed']+=inc[:,2*j:2*j+2]
        words[[a,b]]=it['u'];X[g]+=d@w;used.update((a,b));cost+=1 if k==14 else 2;base+=delta
        selected.append(dict(a=a,b=b,bank=k,group=g,finite_gain_mha2=-1e6*delta));history.append(float(1000*np.sqrt(base)))
    true=1000*la.norm(np.concatenate(X,axis=1)@np.concatenate(X,axis=1).T-F)
    assert abs(true-(history[-1] if history else start_e2))<1e-6
    out=args.output;out.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(out/'warm.npz',**(z|dict(angle_words=words,U=reconstruct_u_vectors(words[76:]/64,z['tree_edges']).reshape(9,127,76))))
    data=dict(tested=tested,screened=len(L),start_e2_mha=start_e2,selected=selected,history_mha=history,exact_warm_e2_mha=true,paid_added=cost)
    (out/'dyads.json').write_text(json.dumps(data,indent=2)+'\n')
    print('Dyads',len(selected),'tested',tested,'paid',cost,'E2',start_e2,true,flush=True)
if __name__=='__main__':main()
