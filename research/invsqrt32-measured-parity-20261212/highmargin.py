"""A competitive-margin counterfactual. Fixed fitted weights per trial.
Count disjoint intervals and false positives in the affine hull. The region
LP in regions.py is a different test with freely refitted weights.
"""
from grow import *
import gzip,math,csv
def diagnostics():
    w=words32() & np.uint64((1<<36)-1-(1<<20))
    trials=json.loads(gzip.decompress(Path('search.json.gz').read_bytes()))['sparse']
    with open('high_margin.csv','w') as f:
        writer=csv.writer(f)
        writer.writerow('target adjusted_margin min_forced actual_required banned intervals affine_hull_conflicts positive_q25_ne_q31 paid_budget'.split())
        for m in sorted(set(q['m'] for q in trials)):
            q=min((q for q in trials if q['m']==m),key=lambda q:q['n'])
            h=np.array(q['h'])
            e=r.copy()
            for j,c in enumerate(h):e+=B[:,j].astype(np.float64)*c
            margin=m-.0018
            a=t-abs(e)<margin
            b=t-abs(e+h[-1]*(1.-2.*A[:,27]))<margin
            assert not np.any(a&b)
            u=a[a|b]
            count=int((u&~np.r_[False,u[:-1]]).sum())
            p=w[a];n=w[b]
            clash=int(sum(np.logical_and.reduce([(np.bitwise_count((n^p[0])&v)&1)==0 for v in space(p)])))
            outside=int(((p>>25^p>>31)&1).sum())
            writer.writerow([m,margin,q['n'],a.sum(),b.sum(),count,clash,outside,4.48*math.log2(margin/1.023061689880273)])
if __name__=='__main__':diagnostics()
