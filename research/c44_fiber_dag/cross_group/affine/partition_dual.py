"""Rank-independent dual screening from the 127x127 primal Gram per changed group.

Entry coefficients exploit biorthogonality. This retains the exact optimal
single symmetric witness for each moved atom without factorizing a tall
1143x127 matrix for every partition.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed

def run(parent,reference,patterns,output):
    with np.load(parent) as z:
        ng,n,_=z['W'].shape
        D=packed(z['angle_words'][76:],z['tree_edges'])
    Q,R=la.qr(D,mode='economic');F=np.load(reference)['F'];B=Q.T@(F@Q)
    outside=la.norm(F-Q@B@Q.T)**2
    del F,Q,D
    u=la.solve_triangular(R.T,np.eye(len(R)),lower=True)
    s=1/la.norm(u,axis=0);u*=s
    bu=B@u
    k=u.T@u
    d=np.sum(u*bu,axis=0)
    norm_bu=np.sum(bu*bu,axis=0)
    G=R.T@R;rt_bu=R.T@bu
    entries=json.loads(patterns.read_text())['results']
    cache={};results=[]
    orig=np.arange(ng*n)//n
    for e in entries:
        key=e['d'],e['control'],e['bias']
        a=np.array(e['left'])-76;b=((a+76)^e['d'])-76
        group=orig.copy();group[a]=orig[b];group[b]=orig[a]
        choices=[]
        for g in np.unique(orig[np.r_[a,b]]):
            members=np.flatnonzero(group==g)
            new=np.flatnonzero(orig[members]!=g);i=members[new]
            groupkey=tuple(members)
            if groupkey not in cache:
                chol=la.cho_factor(G[np.ix_(members,members)],lower=True,check_finite=False)
                bval=rt_bu[np.ix_(members,i)]
                c=la.cho_solve(chol,bval,check_finite=False)
                y2=norm_bu[i]-np.sum(bval*c,axis=0)
                unit=np.zeros((len(members),len(i)));unit[new,np.arange(len(i))]=s[i]
                inv_unit=la.cho_solve(chol,unit,check_finite=False)
                h2=1-np.sum(unit*inv_unit,axis=0)
                hy=d[i]-s[i]*c[new,np.arange(len(i))]
                alpha=hy/(1+h2)
                score=2*(y2-alpha*hy)
                c-=inv_unit*alpha
                cache[groupkey]=(i,alpha,score,c,members)
            i,alpha,score,c,members=cache[groupkey]
            for j in np.argsort(-score)[:5]:
                choices.append((score[j],int(i[j]),alpha[j],c[:,j],members))
        choices.sort(key=lambda x:-x[0])
        best=float(1000*np.sqrt(outside+choices[0][0]));single=best
        if best<=20.1:
            choices=choices[:20]
            ids=[c[1] for c in choices];uu=u[:,ids]
            vs=np.column_stack([bu[:,i]-alpha*u[:,i]-R[:,members]@co
                                for _,i,alpha,co,members in choices])
            norms=la.norm(vs,axis=0);vs/=norms
            uv=uu.T@vs
            H=2*(k[np.ix_(ids,ids)]*(vs.T@vs)+uv*uv.T)
            t=2*np.sum(vs*bu[:,ids],axis=0)
            w=la.lstsq(H,t,cond=1e-10)[0]
            energy=(w@t)**2/(w@H@w)
            best=max(best,float(1000*np.sqrt(outside+energy)))
        results.append(dict(d=key[0],mask=key[1],bias=key[2],single_mha=single,joint_mha=best))
    output.write_text(json.dumps(dict(cases=len(results),single_exclusions=sum(x['single_mha']>20 for x in results),
       joint_exclusions=sum(x['joint_mha']>20 for x in results),rows=results),indent=2)+'\n')
    print('remaining',len(results),'excluded',sum(x['joint_mha']>20 for x in results),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['parent','reference','patterns','output']:p.add_argument(n,type=Path)
    a=p.parse_args();run(a.parent,a.reference,a.patterns,a.output)
