"""Search affine selection relabelings that preserve the head and the legal domain.

One transvection sends i to i xor d if parity(i & control) xor bias is 1.
The parity of control & d is zero, so the action is its own inverse. Two
conjugating Clifford circuits change zero paid gates. Distinct quotient
partitions are keyed by their cross-group pairs; row order inside a group
and within the one-body head is irrelevant for the fit.
"""
from pathlib import Path
import argparse,json
import numpy as np
import scipy.linalg as la
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def packed(u):
    a,b=np.tril_indices(76)
    return ((u[:,a]*u[:,b])*np.where(a==b,1,np.sqrt(2))).T.copy()

def signatures(n,b,r,max_d,cap):
    addresses=np.arange(2048)
    groups=np.where(addresses<n, np.maximum(-1,(addresses-76)//b),r)
    parity=np.array([i.bit_count()%2 for i in range(2048)])
    results={}
    for d in range(1,max_d+1):
        left=addresses[(addresses < (addresses^d)) & (groups != groups[addresses^d])]
        right=left^d
        forbidden=(groups[left]==-1)|(groups[right]==r)
        for ctrl in range(2048):
            if (ctrl&d).bit_count()%2:continue
            used=parity[left&ctrl]
            for bias in range(2):
                sel=(used^bias).astype(bool)
                if sel[forbidden].any():continue
                if not 0<sel.sum()<=cap:continue
                pairs=tuple(zip(left[sel].tolist(),right[sel].tolist()))
                if pairs not in results:results[pairs]=(d,ctrl,bias)
    return results

def main(source,reference,out,max_d,cap,number):
    out.mkdir(exist_ok=True,parents=True)
    z=dict(np.load(source));w=z['W'];r,b,c=w.shape;n=len(z['angle_words'])
    signatures_all=signatures(n,b,r,max_d,cap)
    print('cross-group orbits',len(signatures_all),flush=True)
    u=reconstruct_u_vectors(z['angle_words']/64,z['tree_edges'])
    D=packed(u[76:]);F=np.load(reference)['F'];K=D.T@D
    X=np.concatenate([D[:,g*b:(g+1)*b]@wg for g,wg in enumerate(w)],axis=1)
    E=X@X.T-F;f0=np.sum(E*E);G=D.T@(E@D)
    results=[];models={}
    for pairs,(d,control,bias) in signatures_all.items():
        swaps={}
        for a,t in pairs:
            a-=76;t-=76;ga=a//b;gt=t//b
            swaps.setdefault(ga,[]).append((a,t));swaps.setdefault(gt,[]).append((t,a))
        score=0
        keys=[]
        for g,ex in swaps.items():
            key=(g,tuple(sorted(ex)));keys.append(key)
            if key not in models:
                old=np.arange(g*b,(g+1)*b);new=old.copy()
                removed,incoming=np.array(ex).T
                new[removed-old[0]]=incoming
                gram=K[np.ix_(new,new)]
                sol=la.solve(gram,K[np.ix_(new,removed)],assume_a='pos',check_finite=False)
                loc=np.unique(np.r_[old,incoming]);aidx=np.searchsorted(loc,old)
                t=np.zeros((len(loc),len(ex)))
                t[np.searchsorted(loc,new)]+=sol;t[np.searchsorted(loc,removed)]-=np.eye(len(ex))
                wr=w[g,removed-old[0]]
                p=np.zeros_like(t);p[aidx]=w[g]@wr.T
                vec=np.concatenate((p,t),axis=1)
                h=len(ex);I=np.eye(h);Z=np.block([[0*I,I],[I,wr@wr.T]])
                K0=vec.T@K[np.ix_(loc,loc)]@vec
                G0=vec.T@G[np.ix_(loc,loc)]@vec
                change=2*np.sum(G0*Z)+np.trace((K0@Z)@(K0@Z))
                models[key]=loc,vec,Z,change
            score+=models[key][3]
        for i,key in enumerate(keys):
            a,va,za,_=models[key]
            for other in keys[:i]:
                o,vo,zo,_=models[other]
                m=(va.T@K[np.ix_(a,o)])@vo
                score+=2*np.sum((za@m@zo)*m)
        results.append(dict(pairs=pairs,d=d,control=control,bias=bias,projected_e2_mha=1000*np.sqrt(f0+score)))
    results.sort(key=lambda a:a['projected_e2_mha'])
    record=dict(parent=float(1000*np.sqrt(f0)),count=len(results),max_d=max_d,cap=cap,results=results)
    (out/'screen.json').write_text(json.dumps(record,indent=2));print(results[:2],flush=True)
    for i,rr in enumerate(results[:number]):
        p=np.arange(n);p=p^(np.array([(int(x)&rr['control']).bit_count()%2 for x in p])^rr['bias'])*rr['d']
        assert sorted(p)==list(range(n)) and max(p[:76])<76
        v=w.copy()
        for g in range(r):
            old=np.arange(g*b,(g+1)*b);new=p[76+old]-76
            v[g]=la.solve(K[np.ix_(new,new)],K[np.ix_(new,old)]@w[g],assume_a='pos')
        delta=z['H2_I']-w.sum(1)
        path=out/f'candidate_{i}';path.mkdir(exist_ok=True)
        np.savez_compressed(path/'submission.npz',**dict(z,angle_words=z['angle_words'][p],U=u[p[76:]].reshape(r,b,76),W=v,H2_I=v.sum(1)+delta))
        (path/'recipe.json').write_text(json.dumps(rr,indent=2))
        xp=np.concatenate([D[:,p[76+np.arange(g*b,(g+1)*b)]-76]@v[g] for g in range(r)],axis=1)
        measured=1000*la.norm(xp@xp.T-F)
        assert abs(measured-rr['projected_e2_mha'])<1e-7,(measured,rr)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['source','reference','out']:p.add_argument(k,type=Path)
    p.add_argument('--max-d',type=int,default=15);p.add_argument('--cap',type=int,default=6)
    p.add_argument('--number',type=int,default=4)
    a=p.parse_args();main(a.source,a.reference,a.out,a.max_d,a.cap,a.number)
