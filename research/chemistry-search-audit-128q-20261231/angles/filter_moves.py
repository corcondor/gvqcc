"""Reassess 1-row movers on the one-body and gap constraints."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from pairs import (TOL,reference,prepare,decode,trial_words,pack,project,symmetric,
                   changes,measure,ref,m,direct,stronger)

def classify(source,refs,rows):
    data,S,beta,_=refs
    h=prepare(source,refs)
    params=dict(np.load(source))
    U1=decode(params['angle_words'][:76],h['edges'])
    W=h['W']
    Z=params['H2_I']-W.sum(1)
    parent=measure(params['angle_words'],W,Z,h['edges'],refs)
    X=symmetric(W.transpose(0,2,1)@h['D'])
    H=m.build_h1_prime(data['h1_thc'],S,beta,data['electrons'],Z,X)
    offset=ref.UPPER_ENERGY-data['ecore']+data['electrons']*beta+.5*np.sum(Z**2)
    dz=(W@Z[:,:,None])[:,:,0]
    original=m.lambda_h2(W,Z)
    def evaluate(r,kind):
        i=r['row']
        g,b=divmod(i,127)
        idx,dv=r[kind]
        v=decode(trial_words(h['words'][i],[idx]),h['edges'])
        _,p,s=project(v,h['U'][g],h['inv'][g],b)
        d=(pack(v)[0]-p[0]@h['D'][g])/s[0]
        p[0,b]-=1
        new=W[g]-np.outer(p[0],W[g,b])/s[0]
        hh=H-symmetric(d)*dz[g,b]
        eig,T=np.linalg.eigh(hh)
        match=linear_sum_assignment(-abs(U1@T))[1]
        e1=float(np.linalg.norm((U1.T*eig[match])@U1-hh))
        e2=float(np.sqrt(parent['error_2']**2+dv))
        gap=float(offset+np.sum(abs(eig)-eig))
        lam=float(np.sum(abs(eig))+original-m.lambda_h2(W[g:g+1],Z[g:g+1])
                  +m.lambda_h2(new[None],Z[g:g+1]))
        eff=float(np.sqrt(gap*(2*lam-gap)))
        return dict(row=i,address=76+i,kind=kind,moves=changes(idx),
                    e1=e1,e2=e2,gap=gap,lam=lam,eff=eff)
    tables={}
    # Pair strategy includes the single-edit fallback and the unchanged table.
    selected=[]
    for strategy in ('single','old','best'):
        pts=[]
        for r in rows:
            opts=['single'] if strategy=='single' else ['single',strategy]
            k=min(opts,key=lambda t:r[t][1])
            if r[k][1] < -TOL:
                pts.append(evaluate(r,k))
        e=[a for a in pts if a['e1']<=.02]
        g=[a for a in pts if a['gap']>3.914898]
        valid=[a for a in e if a['gap']>3.914898 and a['lam']>49 and a['gap']<=2*a['lam']]
        cheaper=[a for a in valid if a['eff']<parent['lambda_eff']]
        best=min(valid,key=lambda a:a['eff']) if valid else None
        tables[strategy]=dict(improved_e2=len(pts),one_body_ok=len(e),gap_ok=len(g),
            both_ok=len(valid),lower_lambda_eff=len(cheaper),min_lambda_eff=best,
            near_boundary=sum(abs(a['gap']-3.914898)<1e-10 or abs(a['e1']-.02)<1e-10 for a in pts))
        if best:selected.append(best)
    changed=[evaluate(r,'best') for r in rows if stronger(r)>TOL]
    result=dict(parent=parent,modes=tables,extra=len(changed),
                extra_one_body_ok=sum(a['e1']<=.02 for a in changed),
                extra_gap_ok=sum(a['gap']>3.914898 for a in changed),
                extra_both_ok=sum(a['gap']>3.914898 and a['e1']<=.02 for a in changed),
                extra_cheaper=sum(a['gap']>3.914898 and a['e1']<=.02 and a['eff']<parent['lambda_eff'] for a in changed))
    # Independent full evaluations of the selected row and its narrow alternatives.
    if selected:
        winner=min(selected,key=lambda z:z['eff'])
        r=next(a for a in rows if a['row']==winner['row'])
        verification=direct(source,refs,h,parent,r)
        mm=verification[winner['kind']]['metrics']
        for k,l in [('e1','error_1'),('e2','error_2'),('eff','lambda_eff'),('gap','E_gap')]:
            assert abs(winner[k]-mm[l])<1.e-9,(winner,mm)
        result['independent_min_check']=verification
    special=[a for a in rows if stronger(a)>TOL and max(a['constituents'])>TOL]
    if special:
        entry=max(special,key=stronger)
        result['bad_single_witness']=direct(source,refs,h,parent,entry)
    return result

if __name__=='__main__':
    lines=[json.loads(x) for x in Path(sys.argv[2]).read_text().splitlines()]
    assert sorted(r['row'] for r in lines)==list(range(1143))
    digest=classify(sys.argv[1],reference(),lines)
    Path(sys.argv[3]).write_text(json.dumps(digest,indent=2,allow_nan=False)+'\n')

