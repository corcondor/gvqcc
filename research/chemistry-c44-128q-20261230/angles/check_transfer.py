"""Recheck generated 44-column NPZ files against the official physical evaluator."""
import json, sys
from pathlib import Path
import numpy as np
from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m
from sweep import digest, decode


def check(parent, folder, record):
    orig=np.load(parent)
    root=verify.load_inputs(parent)
    for r in record:
        n=r['kept_two_body_changes']
        name='c44_{}_{:.4f}.npz'.format(n,r['goal'])
        file=folder/name
        p=verify.load_factorization(file)
        p.update(verify.load_fixed_shifts())
        w,z,S,beta=verify.native_inputs(p)
        assert w.shape==(9,127,44)
        with np.load(file) as loaded:
            words=loaded['angle_words']
            edges=loaded['tree_edges']
            assert np.issubdtype(words.dtype,np.integer) and np.all((0<=words)&(words<128))
            np.testing.assert_array_equal(edges,orig['tree_edges'])
            assert digest(words.astype('<i8'))==r['words_le_i64_sha256']
            np.testing.assert_allclose(decode(words[76:],edges).reshape(9,127,76),loaded['U'],rtol=0.,atol=1e-12)
        mask=words!=orig['angle_words']
        assert int(mask[:76].sum())==r['one_body_changes'] and int(mask[76:].sum())==n
        metrics=m.evaluate_dfthc_angle_words(words,w,z,S,beta,root.ref,brot=7,tree_edges=edges,energy_upper=root.energy_upper)
        assert verify.passes_accuracy(metrics)==r['accepted']
        for field,value in r['final'].items():
            np.testing.assert_allclose(metrics[field],value,atol=1.e-9,rtol=0.)
        projected=folder/f'projected_{n}.npz'
        with np.load(projected) as early:
            np.testing.assert_array_equal(early['angle_words'],words)
            np.testing.assert_array_equal(early['tree_edges'],edges)
        p0=verify.load_factorization(projected)
        p0.update(verify.load_fixed_shifts())
        w0,z0,S0,beta0=verify.native_inputs(p0)
        initial=m.evaluate_dfthc_angle_words(words,w0,z0,S0,beta0,root.ref,brot=7,tree_edges=edges,energy_upper=root.energy_upper)
        for field,value in r['before'].items():
            np.testing.assert_allclose(initial[field],value,atol=1.e-9,rtol=0.)
        print(name,'PASS' if r['accepted'] else 'REJECT',int(mask.sum()),metrics['lambda_eff'],flush=True)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    record=json.loads(Path(__file__).with_name('transfer.json').read_text())
    if len(sys.argv)==4:
        n=int(sys.argv[3])
        record=[r for r in record if r['kept_two_body_changes']==n]
        assert record
    check(Path(sys.argv[1]),Path(sys.argv[2]),record)
