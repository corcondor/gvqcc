"""Counterfactual: hold the one-body assignment fixed on every surviving single move."""
import argparse,json
from pathlib import Path
import numpy as np
from collections import Counter
from scipy.optimize import linear_sum_assignment
from pairs import reference
import joint as j

def audit(source,trace):
    j.setup(source,reference())
    data=np.array([v for line in Path(trace).read_text().splitlines() for v in json.loads(line)])
    data=data[(data[:,7]>1.e-10)&(data[:,2]+j.parent['error_2']**2<=.02**2)]
    e,U=np.linalg.eigh(j.H)
    base=linear_sum_assignment(-abs(j.V@U))[1]
    threshold=.02
    counts=Counter()
    changed=Counter()
    changed_sets=Counter()
    residual_delta=[]
    changed_rows=Counter()
    near=0
    for row in np.unique(data[:,0].astype(int)):
        points=data[data[:,0]==row]
        opts=points[:,1].astype(int)
        for rec,vals in zip(points,j.row_candidates(row,opts)):
            dh,_,_,_=vals
            H=j.H+dh
            a,V=np.linalg.eigh(H)
            p=linear_sum_assignment(-abs(j.V@V))[1]
            actual=np.linalg.norm((j.V.T*a[p])@j.V-H)
            fixed=np.linalg.norm((j.V.T*a[base])@j.V-H)
            assert abs(actual-rec[3])<1.e-10
            if p.tolist()!=base.tolist():
                changed_rows.update(map(int,np.where(base!=p)[0]))
                changed_sets[tuple(map(int,np.where(base!=p)[0]))]+=1
            key=('actual_pass' if actual<=threshold else 'actual_fail')+('_fixed_pass' if fixed<=threshold else '_fixed_fail')
            counts[key]+=1
            if fixed<=threshold and rec[4]>3.914898 and rec[6]<j.lam0-1.e-10:
                near+=1
            changed[int(sum(base!=p))]+=1
            residual_delta.append(float(actual-fixed))
    return dict(nontrivial=len(data),status=counts,changed_count=changed,
                most_frequent_changed_sets=changed_sets.most_common(10),
                most_frequent_changed_rows=changed_rows.most_common(12),
                median_actual_minus_fixed=float(np.median(residual_delta)),
                counterfactual_lower_eff=near,
                eigenvalues=e[59:63].tolist())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('trace')
    args=p.parse_args()
    print(json.dumps(audit(args.source,args.trace),indent=2,allow_nan=False))

