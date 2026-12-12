#!/usr/bin/env bash
# Run from the package root. No recorded KMB or receipt is overwritten.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
mkdir -p replay
python build.py replay/q9_36.kmb > replay/count.json
cmp replay/q9_36.kmb q9_36.kmb
(cd replay && python ../projection/d5.py) | tee replay/d5_build.log
cmp replay/d5_36.kmb projection/d5_36.kmb
python certify.py replay/q9_36.kmb > replay/equivalence.json
python certify.py replay/d5_36.kmb > replay/d5_equivalence.json
(cd replay && python ../projection/early.py) | tee replay/early_build.log
cmp replay/early36.kmb projection/early36.kmb
python certify.py replay/early36.kmb > replay/early_equivalence.json
python projection/early_factor.py > replay/cubic.json
python audit.py > replay/windows.json
for file in count equivalence d5_equivalence early_equivalence cubic windows; do cmp replay/$file.json receipts/$file.json; done
python - <<'PY'
from projection.emit import project,ROOT
import json
assert json.loads(json.dumps(project(ROOT/'compact36.kmb')))==json.loads((ROOT/'projection/b534.json').read_text())
print('PASS. All three KMB files, three symbolic checks, 17 windows and the 191-word projection were reproduced.')
PY
python search/replay64.py
python projection/rediscover.py
