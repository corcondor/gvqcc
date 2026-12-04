"""All 11-bit rank-one affine involutions preserving the 1,219 legal and 76 head rows."""
from pathlib import Path
import argparse, collections, hashlib, json
import numpy as np

def kernel(equations,variables):
    pivots={}
    for equation in equations:
        x=int(equation)
        while x and x.bit_length()-1 in pivots: x^=pivots[x.bit_length()-1]
        if x: pivots[x.bit_length()-1]=x
    generators=[]
    for j in range(variables):
        if j in pivots:continue
        x=1<<j
        for p,eq in sorted(pivots.items()):
            if (x&eq).bit_count()&1:x|=1<<p
        generators.append(x)
    solution=[0]
    for g in generators:solution.extend([s^g for s in solution])
    return solution

def enumerate_all(output):
    ids=np.arange(2048)
    labels=np.where(ids<76,-1,np.where(ids<1219,(ids-76)//127,9))
    parity=np.array([i.bit_count()%2 for i in range(2048)],dtype=bool)
    stats=collections.Counter();hist=collections.Counter();maxpart=0;small=0
    records=[]
    for d in range(1,2048):
        partner=ids^d
        legal=(labels!=labels[partner])&(ids<partner)
        a=ids[legal];b=partner[legal]
        forbidden=(labels[a]==-1)|(labels[b]==9)
        eq=a[forbidden].tolist()
        controls=kernel([d]+[int(i)|2048 for i in eq],12)
        stats['all_legal_parameter_triples']+=len(controls)
        left=a[~forbidden];right=b[~forbidden]
        signatures={}
        for term in controls:
            mask=term&2047;bias=term>>11
            take=parity[left&mask]^(bias==1)
            if not take.any():
                stats['group_preserving_triples']+=1
                continue
            stats['moving_triples']+=1
            key=np.packbits(take).tobytes()
            if key not in signatures:
                indices=left[take]
                signatures[key]=dict(d=d,control=mask,bias=bias,pair_count=len(indices),
                                     left=indices.tolist())
        for ent in signatures.values():
            records.append(ent);hist[ent['pair_count']]+=1
            if ent['d']<=31 and ent['pair_count']<=10:small+=1
        if signatures:stats['distinct_displacements']+=1
        maxpart=max(maxpart,len(signatures))
    result=dict(**stats,unique_partitions=len(records),max_per_displacement=maxpart,
                restricted_85=small,counts_by_swaps=dict(sorted(hist.items())),
                results=records)
    output.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print({k:v for k,v in result.items() if k not in ('results','counts_by_swaps')},flush=True)
    print('swap range',min(hist),max(hist),'bytes',output.stat().st_size,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);args=p.parse_args()
    enumerate_all(args.out)
