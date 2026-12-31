"""For the one pair surviving both gap and lambda tests, change one of the first 76 rows."""
import sys,json
import numpy as np
from scipy.optimize import linear_sum_assignment
import joint as j
from pairs import decode,reference,measure,trial_words,m,pack

def audit(source,moves,first=None):
    refs=reference()
    data,S,beta,_=refs
    j.setup(source,refs)
    W=j.W.copy()
    words=j.params['angle_words'].copy()
    edges=j.h['edges']
    V=j.V
    def assignment(matrix,Q):
        return linear_sum_assignment(-np.abs(matrix@Q))[1]
    original=assignment(V,np.linalg.eigh(j.H)[1])
    used=set()
    for addr,col,step in moves:
        words[addr,col]=(words[addr,col]+step)%128
        g,b=divmod(addr-76,127)
        assert 0<=g<9 and g not in used
        used.add(g)
        D=j.h['D'][g]
        v=pack(decode(words[[addr]],edges))[0]
        r=np.linalg.solve(D@D.T,D@v)
        den=r[b]
        r[b]-=1
        W[g]-=np.outer(r,W[g,b])/den
    Z=(W.sum(1)+j.Z)-W.sum(1)
    pair=measure(words,W,Z,edges,refs)
    assert pair['error_2']<=.02 and pair['E_gap']>3.914898 and pair['lambda_eff']<j.lam0-1.e-10
    X=m.reconstruct_x(decode(words[76:],edges).reshape(9,127,76),W)
    X=np.tril(X)+np.tril(X,-1).swapaxes(2,3)
    H=m.build_h1_prime(data['h1_thc'],S,beta,data['electrons'],Z,X)
    e,Q=np.linalg.eigh(H)
    def evaluate(U,order):
        return float(np.linalg.norm((U.T*e[order])@U-H))
    before=assignment(V,Q)
    assert abs(evaluate(V,before)-pair['error_1'])<1.e-9
    result=dict(parent=j.parent,changes=moves,pair=pair,
                changed_rows=np.flatnonzero(before!=original).tolist(),
                counterfactual_e1=evaluate(V,original))
    if first is not None:
        row,col,step=first
        assert 0<=row<76 and 0<=col<75 and step in (-1,1)
        V=V.copy()
        words[row,col]=(words[row,col]+step)%128
        V[row]=decode(words[[row]],edges)[0]
        result['first']=first
    attempts=[]
    for row in range(76):
        U=V.copy()
        for k,u in enumerate(decode(trial_words(words[row],np.arange(150)),edges)):
            U[row]=u
            order=assignment(U,Q)
            err=evaluate(U,order)
            changed=np.flatnonzero(order!=original).tolist()
            attempts.append(dict(e1=err,change=[row,k//2,1 if k%2==0 else -1],
                                 changed_rows=changed,nontrivial=bool(np.linalg.norm(u-V[row])>1.e-10)))
    result.update(tested=len(attempts),nontrivial=sum(r['nontrivial'] for r in attempts),
                  restored=sum(not r['changed_rows'] for r in attempts),
                  passed=sum(r['e1']<=.02 for r in attempts),
                  restored_passed=sum(r['e1']<=.02 and not r['changed_rows'] for r in attempts))
    result['passing_moves']=sorted((r for r in attempts if r['e1']<=.02),key=lambda r:r['e1'])
    for kind,subset in [('best',attempts),('best_restored',[r for r in attempts if not r['changed_rows']])]:
        if not subset: continue
        pick=min(subset,key=lambda r:r['e1'])
        mod=words.copy()
        addr,col,step=pick['change']
        mod[addr,col]=(mod[addr,col]+step)%128
        metrics=measure(mod,W,Z,edges,refs)
        assert abs(metrics['error_1']-pick['e1'])<1.e-9
        result[kind]=dict(candidate=pick,metrics=metrics)
    return result

if __name__=='__main__':
    print(json.dumps(audit(sys.argv[1],json.loads(sys.argv[2]),json.loads(sys.argv[3]) if len(sys.argv)>3 else None),indent=2,allow_nan=False))

