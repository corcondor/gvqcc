"""Replay the physical evaluator for every saved transfer and check two-body trials."""
import json, sys, hashlib
from pathlib import Path
import numpy as np
from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m
from sweep import matrix,e2,decode
from prune import interaction

def validate(filename,reference,orig,root):
    expected = json.loads(reference.read_text())
    observed = json.loads(filename.read_text())
    assert len(expected) == len(observed)
    for ref,result in zip(expected,observed):
        source=Path(result['output'])
        assert ref['output']==result['output']
        sha=hashlib.sha256(source.read_bytes()).hexdigest()
        assert sha==result['sha256']
        data=dict(np.load(source))
        w=data['angle_words']
        counts=(w!=orig['angle_words'])
        assert counts.shape==(1219,75)
        assert result['one']==ref['one']==int(counts[:76].sum())
        assert result['two']==ref['two']==int(counts[76:].sum())
        assert result['total']==ref['total']==int(counts.sum())
        assert np.issubdtype(w.dtype,np.integer) and np.all((0<=w)&(w<128))
        np.testing.assert_array_equal(data['tree_edges'],orig['tree_edges'])
        np.testing.assert_allclose(data['U'],decode(w[76:],orig['tree_edges']).reshape(9,127,76),atol=1.e-12,rtol=0)
        p=verify.load_factorization(source)
        p.update(verify.load_fixed_shifts())
        W,z,S,beta=verify.native_inputs(p)
        assert W.shape==(9,127,44)
        metrics=m.evaluate_dfthc_angle_words(w,W,z,S,beta,root.ref,brot=7,tree_edges=orig['tree_edges'],energy_upper=root.energy_upper)
        assert verify.passes_accuracy(metrics)==ref['physical']==result['physical']
        for k in metrics:
            np.testing.assert_allclose(metrics[k],ref['metrics'][k],atol=1.e-9,rtol=0)
            np.testing.assert_allclose(metrics[k],result['metrics'][k],atol=1.e-9,rtol=0)
        print(source,'physical PASS' if result['physical'] else 'physical REJECT',result['total'],metrics['lambda_eff'],flush=True)

def test_traces(ref,orig,F):
    path=Path(ref.name)
    expected=json.loads(ref.read_text())
    observed=json.loads(path.read_text())
    assert len(expected)==len(observed)
    seed=path.stem[3:]
    for r,s in zip(expected,observed):
        for key in ('step','rate','changes','count','pair_count'):
            assert r[key]==s[key]
        np.testing.assert_allclose(r['error'],s['error'],atol=1.e-11,rtol=0)
    k=min(range(len(observed)),key=lambda j:observed[j]['error'])
    z=np.load('trial%s_%d.npz'%(seed,k))
    assert np.count_nonzero(orig['angle_words'][76:]!=z['word'])==observed[k]['changes']
    result=e2(matrix(z['word'],orig['tree_edges'],z['W'])[1],F)
    np.testing.assert_allclose(result,observed[k]['error'],atol=1.e-11,rtol=0)
    print('two-body',seed,k,result,flush=True)

def test_pair(orig,F):
    z=np.load('start14000.npz')
    w,W=z['word'],z['W']
    q=np.load('trial14000_pair_0.npz')['word']
    edges=orig['tree_edges']
    idx=np.where(np.sum(w!=q,axis=1)==2)[0][0]
    D,X=matrix(w,edges,W)
    U=X.reshape(-1,2926)
    E=U.T@U-F
    row=np.array([idx])
    delta=interaction(w,edges,W,D,X,E,row,q[row])[0][0]
    v=w.copy()
    v[row]=q[row]
    D2=matrix(v,edges,W)[0]
    j=idx//127
    C=D2[j]@D[j].T@np.linalg.inv(D[j]@D[j].T)
    T=W.copy()
    T[j]=np.linalg.solve(C.T,W[j])
    changed=T.transpose(0,2,1)@D2
    np.testing.assert_allclose(delta,e2(changed,F)**2-e2(X,F)**2,atol=1.e-14,rtol=0)
    print('paired prediction',idx,delta,flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    here=Path(__file__).resolve().parent
    orig=dict(np.load('parent.npz'))
    F=np.load('rank/matrix.npz')['F']
    test_pair(orig,F)
    for ref in sorted(here.glob('log*.json')):
        test_traces(ref,orig,F)
    root=verify.load_inputs('parent.npz')
    for name in sys.argv[1:]:
        validate(Path(name),here/name,orig,root)
