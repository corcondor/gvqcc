"""Evaluate immutable input angles and new W/H2_I using the official physical evaluator."""
import json, hashlib, sys
from pathlib import Path
from dfthcsos import verify
import numpy as np

def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def inspect(path, parent, base, a9):
    with np.load(path, allow_pickle=False) as p:
        assert set(p.files)==set(parent)
        for k in set(parent)-{'W','H2_I'}:
            np.testing.assert_array_equal(p[k],parent[k])
        params = verify.load_factorization(path)
        params.update(verify.load_fixed_shifts())
        w,W,S,b = verify.native_inputs(params)
        obj = verify.SubmissionInputs(Path(path),params,base.ref,w,W,S,b,base.energy_upper)
        met = verify.evaluate_words(obj,p['angle_words'],p['tree_edges'],7)
        contraction = w @ W[:,:,None] - base.w @ base.W[:,:,None]
        result = dict(sha256=digest(path), columns=w.shape[-1], metrics=met,
                      max_contraction_change=float(np.max(np.abs(contraction))),
                      offset_norm_squared_change=float(np.sum(W*W)-np.sum(base.W*base.W)),
                      physical_checks=bool(verify.passes_accuracy(met)))
        if a9:
            h=verify.heuristic_costs(76,9,127,w.shape[-1],7)
            rc=dict(angles_qubits=128, toffoli=6026+h['toffoli'],qubits=35+h['persistent_qubits']+max(82,h['temporary_qubits']))
            score=verify.score_from_metrics(met,rc)
            result.update(resources=rc,score=float(score) if np.isfinite(score) else None,
                          diagnostic_cost_only=rc['toffoli']*rc['qubits']*met['lambda_eff'],
                          rejection=verify.rejection_reason(met,rc))
        return result

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions")
    src=Path('parent/submission.npz')
    base=verify.load_inputs(src)
    parent=dict(np.load(src,allow_pickle=False))
    a9=base.w.shape[-1]==45
    values={p:inspect(p,parent,base,a9) for p in [str(src),*sys.argv[1:]]}
    print(json.dumps(values,indent=2,allow_nan=False))
