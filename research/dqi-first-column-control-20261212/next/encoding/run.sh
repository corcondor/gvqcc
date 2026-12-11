#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python -B encoding.py "$@" > repeated_encoding.json
python -B projected.py "$@" > repeated_projected.json
python -B - <<'PY'
import json
from pathlib import Path
for script in ('encoding','projected'):
    x=json.loads(Path(script+'.json').read_text())
    y=json.loads(Path('repeated_'+script+'.json').read_text())
    if 'panel' not in y: x.pop('panel')
    assert x==y
    print(script,'identical results',y['structured']['counts'],y.get('panel',{}).get('counts'))
PY
