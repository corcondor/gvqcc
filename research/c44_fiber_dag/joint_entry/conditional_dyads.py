"""Optimize all 44 factors of the changed group for each two-row entry swap."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg as la
from donor_screen import packed


def captured_energy(matrix, channels):
    if len(matrix) < channels:
        vals = la.eigvalsh(matrix,check_finite=False)
    else:
        vals = la.eigvalsh(matrix,subset_by_index=[len(matrix)-channels,len(matrix)-1],check_finite=False)
    return np.maximum(vals,0)@np.maximum(vals,0)


def search(parent,ref_path,out,group_ids):
    z=np.load(parent)
    w=z['W']; words=z['angle_words']; edges=z['tree_edges']
    r,b,c=w.shape
    F=np.load(ref_path)['F']
    D=packed(words[76:],edges).reshape(len(F),r,b).transpose(1,0,2)
    X=D@w
    flat=np.column_stack(list(X))
    residual=F-flat@flat.T
    e2_orig=float(1000*la.norm(residual))
    reports=[]
    for g in group_ids:
        x=X[g];T=residual+x@x.T
        q,R=la.qr(D[g],mode="economic"); tq=T@q; h=q.T@tq
        target_sq=np.sum(T**2)
        unchanged=1000*np.sqrt(max(0,target_sq-captured_energy(h,c)))
        start=76+b*g
        pairs=np.array([(i,j) for i in range(start,start+b) for j in range(i+1,min(start+b,16*((i>>4)+1)))])
        dual=la.solve_triangular(R.T,np.eye(b),lower=True)
        fixed=[]
        for i,j in pairs-start:
            ortho,_=la.qr(dual[:,[i,j]],mode='full',check_finite=False)
            common=ortho[:,2:]
            fixed.append((ortho[:,:2],common,np.ascontiguousarray(common.T@h@common)))
        candidates=[];improved=[];degenerate=0
        for k in range(15):
            sl=slice(5*k,5*k+5)
            for offset in range(0,len(pairs),96):
                selected=pairs[offset:offset+96];n=len(selected)
                newwords=words[selected].copy()
                newwords[:,0,sl],newwords[:,1,sl]=words[selected[:,1],sl],words[selected[:,0],sl]
                atoms=packed(newwords.reshape(-1,75),edges)
                y=(q.T@atoms).reshape(b,n,2).transpose(1,0,2)
                ta=T@atoms
                bt=(tq.T@atoms).reshape(b,n,2).transpose(1,0,2)
                a=atoms.reshape(len(q),n,2).transpose(1,0,2)
                ta=ta.reshape(len(q),n,2).transpose(1,0,2)
                gram=a.transpose(0,2,1)@a
                at=a.transpose(0,2,1)@ta
                for m,ids in enumerate(selected):
                    u,common,hc=fixed[offset+m]
                    yc=y[m]-u@(u.T@y[m])
                    G=gram[m]-yc.T@yc
                    vals,V=la.eigh(G,check_finite=False)
                    mask=vals>1.e-11
                    if not np.all(mask):degenerate+=1
                    S=V[:,mask]/np.sqrt(vals[mask])
                    border=bt[m]-h@yc
                    corner=at[m]-yc.T@bt[m]-bt[m].T@yc+yc.T@h@yc
                    h2=np.empty((len(hc)+S.shape[1],len(hc)+S.shape[1]))
                    h2[:b-2,:b-2]=hc
                    cross=common.T@border@S
                    h2[:b-2,b-2:]=cross;h2[b-2:,:b-2]=cross.T
                    h2[b-2:,b-2:]=S.T@corner@S
                    err=float(1000*np.sqrt(max(0,target_sq-captured_energy(h2,c))))
                    it=dict(group=g,bank=k,rows=ids.tolist(),e2_mha=err,delta_vs_same_refit_mha=err-unchanged)
                    candidates.append(it)
                    if err<unchanged-1.e-7:improved.append(it)
            if k%5==4: print('group',g,'bank',k,'best',min(i['e2_mha'] for i in candidates),flush=True)
        candidates.sort(key=lambda v:v['e2_mha'])
        # For the best swap recreate the entire dictionary and its block optimum independently.
        best=candidates[0];newwords=words[start:start+b].copy();i,j=np.array(best['rows'])-start
        sl=slice(5*best['bank'],5*best['bank']+5);newwords[[i,j],sl]=newwords[[j,i],sl].copy()
        dnew=packed(newwords,edges);qq,_=la.qr(dnew,mode='economic')
        ev,v=la.eigh(qq.T@T@qq,subset_by_index=[b-c,b-1],check_finite=False)
        bestx=qq@(v*np.sqrt(np.maximum(ev,0)))
        dense=float(1000*la.norm(T-bestx@bestx.T))
        np.testing.assert_allclose(best['e2_mha'],dense,rtol=5.e-8,atol=2.e-7)
        reports.append(dict(group=g,original_mha=e2_orig,same_dictionary_refit_mha=float(unchanged),
                            compared=len(candidates),beneficial=len(improved),rank_deficient=degenerate,
                            best_dense_mha=dense,top=candidates[:30]))
        out.write_text(json.dumps(reports,indent=2)+'\n')
        print(reports[-1]['group'],reports[-1]['beneficial'],best,flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ('parent','reference','out'):ap.add_argument(n,type=Path)
    ap.add_argument('--groups',nargs='+',type=int,default=list(range(9)))
    args=ap.parse_args();search(args.parent,args.reference,args.out,args.groups)
