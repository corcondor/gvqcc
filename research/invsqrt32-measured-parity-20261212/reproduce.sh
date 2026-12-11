#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p cache
python recover.py cache/parent.kmb
python triples.py cache/parent.kmb runs/plan.json cache/best.kmb
cmp invsqrt.kmb cache/best.kmb
python audit.py cache/parent.kmb runs/plan.json invsqrt.kmb cache/audit.json
cmp runs/audit.json cache/audit.json
python evaluate.py cache/parent.kmb invsqrt.kmb cache/exact.json
cmp runs/exact.json cache/exact.json
cmp runs/required.csv cache/required.csv
python proof/check_relations.py cache/parent.kmb >cache/obstruction.json
cmp proof/obstruction.json cache/obstruction.json
python proof/regenerate.py cache/parent.kmb >cache/relations.json
cmp proof/relations.json cache/relations.json
python select/check_triples.py cache/parent.kmb >cache/triples_check.json
cmp select/triples_check.json cache/triples_check.json
python upstream/emit.py cache/parent.kmb upstream/winr.json cache/fused.kmb fused
python measured.py cache/parent.kmb upstream/winr.json cache/hmr.kmb
python fast.py cache/parent.kmb upstream/winr.json cache/fast.kmb
python triples.py cache/parent.kmb upstream/winr.json cache/triples.kmb
python triples.py cache/parent.kmb runs/fit_0.02_0.json cache/four.kmb
python - <<'PY'
from pathlib import Path
from hashlib import sha256
import json
for f in ['fused','hmr','fast','triples','four','best','parent']:
    name={'parent':'ref75','best':'best_1','fused':'fused_1'}.get(f,f)
    z=json.load(open('receipts/'+name+'.json'))
    assert z['status']=='PASS' and z['verified_shots']==3133452
    assert z['circuit_sha256']==sha256(Path(f'cache/{f}.kmb').read_bytes()).hexdigest(),f
print('OK: all 7 KMB hashes, parent, exact phases, selector, output wires and integer witnesses')
PY
