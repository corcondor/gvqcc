"""Independent-group combinations of single-word moves with a trace-norm bound."""
import argparse,hashlib,json,time
from pathlib import Path
from itertools import combinations
import numpy as np
import joint as j
from pairs import reference,measure,decode,pack,changes

def assert_direct(rows,ids,refs,estimated):
    words=j.params['angle_words'].copy()
    W=j.W.copy()
    used=set()
    details=[]
    for i in ids:
        row,k=map(int,rows[i,:2])
        g,b=divmod(row,127)
        assert g not in used
        used.add(g)
        c,x=changes(k)[0]
        details.append(dict(row=row,address=row+76,group=g,column=c,step=x))
        words[row+76,c]=(words[row+76,c]+x)%128
        v=pack(decode(words[[row+76]],j.h['edges']))[0]
        D=j.h['D'][g]
        r=np.linalg.solve(D@D.T,D@v)
        s=r[b]
        r[b]-=1
        W[g]-=np.outer(r,W[g,b])/s
    H2_I=W.sum(1)+j.Z
    met=measure(words,W,H2_I-W.sum(1),j.h['edges'],refs)
    for label,val in zip(['error_1','error_2','E_gap','Lambda','lambda_eff'],estimated):
        assert abs(met[label]-val)<1.e-9,(label,met[label],val)
    return dict(moves=details,metrics=met)

def single_summary(a,refs):
    mask1=a[:,3]<=.02
    mask2=a[:,2]+j.parent['error_2']**2<=.02**2
    mask3=(a[:,4]>3.914898)&(a[:,5]>49)&(a[:,4]<=2*a[:,5])
    reduced=a[:,6]<j.lam0-1.e-10
    result={}
    for key,filter1 in [('screened',np.ones(len(a),bool)),('distinct',a[:,7]>1.e-10),
                        ('improved',a[:,2]<-1.e-12)]:
        n=filter1&mask2
        ok=n&mask1&mask3
        vals=np.flatnonzero(ok)
        r=dict(candidates=int(filter1.sum()),e2=int(n.sum()),e1_and_e2=int(sum(n&mask1)),
               gap_and_e2=int(sum(n&mask3)),all_physical=int(ok.sum()),
               lower_eff=int(sum(ok&reduced)),lower_bound_margin=1.e-10)
        if len(vals) and key=='distinct':
            best=min(vals,key=lambda i:a[i,6])
            _,_,d,e1,g,L,eff,_=a[best]
            r['best']=assert_direct(a,[best],refs,[e1,(j.parent['error_2']**2+d)**.5,g,L,eff])
        result[key]=r
    return result

def build(a):
    eig,T=np.linalg.eigh(j.H)
    sign=(T*np.sign(eig))@T.T
    n=len(a)
    ds=np.empty((n,2926))
    p=np.empty_like(ds)
    dr=np.empty(n);dg=np.empty(n)
    dl=np.empty(n);weight=np.empty(n)
    rownums=a[:,0].astype(int)
    for row in np.unique(rownums):
        where=np.flatnonzero(rownums==row)
        g,b=divmod(row,127)
        options=a[where,1].astype(int)
        for i,(dh,z,d,w) in zip(where,j.row_candidates(row,options)):
            ds[i]=d
            p[i]=j.h['ax'][g,b]+.5*j.h['n'][g,b]*d
            weight[i]=-j.W[g,b]@j.Z[g]
            tr=np.trace(dh)
            deriv=np.sum(sign*dh)
            dr[i]=2*z+deriv+tr
            dg[i]=deriv-tr
            dl[i]=z
    return ds,p,weight,dg,dr,dl

def audit(input_file,refs):
    start=time.time()
    batches=[json.loads(line) for line in Path(input_file).read_text().splitlines()]
    assert len(batches)==1143 and all(all(v[0]==r for v in b) for r,b in enumerate(batches))
    records=np.array([v for b in batches for v in b])
    stats=dict(tried_singles=1143*150,parent=j.parent,
               singles=single_summary(records,refs))
    print('single',stats,flush=True)
    e2=j.parent['error_2']**2
    a=records[(records[:,7]>1.e-10)&(e2+records[:,2]<=.02**2)]
    ds,p,weight,dg,dr,dl=build(a)
    g0=j.parent['E_gap']
    r0=2*j.parent['Lambda']-g0
    print('built',len(a),'negative R increments',int((dr<0).sum()),time.time()-start,flush=True)
    group=(a[:,0].astype(int)//127)
    indices=[np.flatnonzero(group==k) for k in range(9)]
    cuts=[0,0,0,0,0,0]
    best=None
    for gi,gj in combinations(range(9),2):
        i,k=indices[gi],indices[gj]
        cuts[0]+=len(i)*len(k)
        R=r0+dr[i,None]+dr[k]
        G=np.maximum(3.914898,g0+dg[i,None]+dg[k])
        assert R.min()>0
        aa,bb=np.where(R*G < j.lam0**2+1.e-8)
        cuts[1]+=len(aa)
        for begin in range(0,len(aa),512):
            idx=i[aa[begin:begin+512]]
            jdx=k[bb[begin:begin+512]]
            x,y,u,v=ds[idx],ds[jdx],p[idx],p[jdx]
            dot=lambda a,b: np.einsum('ij,ij->i',a,b)
            delta=a[idx,2]+a[jdx,2]+4*(dot(x,y)*dot(u,v)+dot(x,v)*dot(y,u))
            ok=e2+delta<.02**2+1.e-15
            cuts[2]+=int(ok.sum())
            for m,n,d in zip(idx[ok],jdx[ok],delta[ok]):
                H=j.symmetric(ds[m]*weight[m]+ds[n]*weight[n])
                e1,g,L,eff=j.physical(H,dl[m]+dl[n])
                if g<=3.914898 or L<=49 or eff>=j.lam0-1.e-10:
                    continue
                cuts[3]+=1
                if e1>.02:continue
                cuts[4]+=1
                if e2+d>.02**2:continue
                cuts[5]+=1
                if best is None or eff<best[0]:
                    best=(eff,[m,n],[e1,(e2+d)**.5,g,L,eff])
        if gj==8:print(gi,cuts,round(time.time()-start,1),flush=True)
    stats['pairs']=dict(per_group=list(map(len,indices)),all_pairs=cuts[0],bound_retained=cuts[1],
                        e2_retained=cuts[2],lower_eff_gap_ok=cuts[3],also_e1=cuts[4],all_checked=cuts[5])
    if best is not None:
        stats['best_pair']=assert_direct(a,best[1],refs,best[2])
    return stats

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('trace')
    p.add_argument('output')
    args=p.parse_args()
    refs=reference()
    j.setup(args.source,refs)
    result=audit(args.trace,refs)
    Path(args.output).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
