"""Use official one-body checks for all 17 records; re-evaluate all tensors for the first."""
import json,sys
from pathlib import Path
import numpy as np
from pairs import reference,decode,pack,m,measure

def verify(source,records):
    refs=reference()
    data,S,beta,F=refs
    params=dict(np.load(source))
    W=params['W'].copy()
    Z=params['H2_I']-W.sum(1)
    edges=params['tree_edges']
    original=params['angle_words']
    D=pack(decode(original[76:],edges).reshape(9,127,76))
    base=[entry for entry in records[0]['changes'] if entry[0]>=76]
    for addr,col,step in base:
        g,b=divmod(addr-76,127)
        word=original[[addr]].copy()
        word[0,col]=(word[0,col]+step)%128
        v=pack(decode(word,edges))[0]
        r=np.linalg.solve(D[g]@D[g].T,D[g]@v)
        den=r[b]
        r[b]-=1
        W[g]-=np.outer(r,W[g,b])/den
    H2_I=Z+W.sum(1)
    Z=H2_I-W.sum(1)
    checks=[]
    for i,r in enumerate(records):
        assert [x for x in r['changes'] if x[0]>=76]==base
        words=original.copy()
        for addr,col,step in r['changes']:
            words[addr,col]=(words[addr,col]+step)%128
        if i==0:
            metrics=measure(words,W,Z,edges,refs)
            X=m.reconstruct_x(decode(words[76:],edges).reshape(9,127,76),W)
            X=np.tril(X)+np.tril(X,-1).swapaxes(2,3)
            assert metrics['error_2']<=.02 and metrics['E_gap']>3.914898
            assert abs(metrics['error_1']-r['e1'])<1.e-9
            diffs=[[int(a),int(c),int(original[a,c]),int(words[a,c])] for a,c in zip(*np.where(words!=original))]
        e1=m.h1_thc_reconstruction_error(decode(words[:76],edges),data['h1_thc'],S,beta,data['electrons'],Z,X)
        assert e1<=.02 and abs(e1-r['e1'])<1.e-9
        checks.append(dict(last_change=r['changes'][-1],verified_e1=e1))
    return dict(minimum_bank_example=dict(changed_words=diffs,metrics=metrics),checks=checks)

if __name__=='__main__':
    print(json.dumps(verify(sys.argv[1],json.loads(Path(sys.argv[2]).read_text())['records']),indent=2,allow_nan=False))

