#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
dir="$(cd "$(dirname "$0")" && pwd)"
target="$dir"
if [[ "${DIRECT:-0}" == 1 ]]; then target="$dir/direct"; fi
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
g++ -O3 -march=native -std=c++17 "$dir/eliminate.cpp" -o eliminate
python "$dir/scan.py"
./eliminate < matrix.bin > proof 2> log
python "$dir/certificate.py" --create
cmp dual.json "$target/dual.json"
python "$dir/pairs.py" --create
python "$dir/guard.py" --matrix
./eliminate < matrix.bin > proof 2> log
python "$dir/guard.py" --create
python "$dir/branch.py" --create
python - "$target" <<'PY'
from pathlib import Path
import base64,json,sys,zlib
def read(path):
    doc=json.load(open(path))
    rows=doc if isinstance(doc,list) else doc.get('cases',[])
    for r in rows:
        for k in ('parity_zlib_base64','parity'):
            if k in r:r[k]=zlib.decompress(base64.b64decode(r[k]))
    return doc
for f in ['witnesses.json','pairs.json','guard_summary.json','guard_witnesses.json','branch.json']:
    assert read(Path(sys.argv[1])/f)==read(f), f
print('PASS. Regenerated witnesses agree.')
PY
