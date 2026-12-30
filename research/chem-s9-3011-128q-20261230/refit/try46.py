"""Exact metrics and cost including the additional ensemble component."""
import json
from search import search, Augment
from export import write
import numpy as np
from dfthcsos import verify
from pathlib import Path
import sys
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED, ZipInfo

def main(src, work):
    m = Augment('cache.npz')
    loops = [(110,2e-8,8e-6), (95,7e-8,1e-6), (100,1.5e-7,2e-7),
             (140,3.5e-7,1e-7), (120,6e-7,1e-7)]
    parent = dict(np.load(src/'submission.npz',allow_pickle=False))
    ref = json.loads((Path(__file__).resolve().parents[1]/'records'/'s9_source.json').read_bytes())
    if sha256((src/'submission.npz').read_bytes()).hexdigest()!=ref['npz_sha256']:
        raise ValueError('Requires S9')
    d = verify.heuristic_costs(76,9,127,46,7)
    assert d['qubits']==370 and d['toffoli']==6500
    total = 2*ref['paid'] + d['toffoli']
    best = ref['score']
    winner = None
    report = []
    for eps in (0.1361,0.131,0.12,0.11,0.09,0.07):
        sol = work/('fit_'+str(eps)+'.npz')
        row = dict(gap_reduction=eps)
        inc = search(m,eps,sol,loops)
        if sol.exists():
            doc = {**parent,**dict(np.load(sol,allow_pickle=False))}
            inputs = verify.load_inputs(doc)
            metrics = verify.evaluate_words(inputs,doc['angle_words'],doc['tree_edges'],7)
            score = metrics['lambda_eff']*total*ref['num_qubits']
            valid = bool(verify.passes_accuracy(metrics))
            row.update(metrics=metrics, score_estimate=score, meets_thresholds=valid)
            if valid and score<best:
                best = score
                winner = sol
        else:
            row['reason']='No feasible two-body residual on this path'
        report.append(row)
        print(row,flush=True)
        (work/'search.json').write_text(json.dumps(report,indent=2,default=float)+'\n')
    if winner is None:
        print('No reduction found. No candidate exported.')
        return
    dst=work/'C46'
    write(src,winner,dst)
    with ZipFile(work/'Chemistry_3011_S9_C46_128Q.zip','x') as z:
        for f in sorted(dst.iterdir()):
            z.writestr(ZipInfo(f.name,(2026,12,30,0,0,0)),f.read_bytes(),compress_type=ZIP_DEFLATED,compresslevel=9)
    print(winner.name,best,'pending both salts')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Use Python without -O')
    main(Path(sys.argv[1]).resolve(),Path.cwd())
