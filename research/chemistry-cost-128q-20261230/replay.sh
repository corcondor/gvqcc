#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
(cd "$here" && sha256sum -c SHA256SUMS --quiet)
mkdir "${1:?specify a new working directory}"
cd "$1"
for pair in W15:3012 A9:3013; do
    name=${pair%:*}
    paid=${pair#*:}
    result=W15R
    if [ "$name" = A9 ]; then result=A9R2; fi
    parent="Chemistry_${paid}_${name}_128Q.zip"
    output="Chemistry_${paid}_${result}_128Q.zip"
    python "$here/prepare.py" extract "$here/$parent" "$name"
    python "$here/prepare.py" extract "$here/$output" "$result"
    bash "$here/verify/review.sh" "$name" "records/$name"
    bash "$here/verify/review.sh" "$result" "records/$result" "$name"
    if [ "${REFIT:-0}" = 1 ]; then
        bash "$here/fit/run.sh" "$name" "fit-$name"
        python "$here/prepare.py" package "$name" "fit-$name/result.npz" "rebuilt-$name"
        cmp "$here/$output" "rebuilt-$name.zip"
    fi
done
python "$here/compare.py" records > baseline.json
python - "$here" <<'PY'
from pathlib import Path
import json,sys
def read(path):return json.loads(Path(path).read_bytes())
current=read('baseline.json')
saved=read(Path(sys.argv[1])/'baseline.json')
if not __debug__:raise RuntimeError('Do not disable assertions')
for a,b in zip(current['ranking'],saved['ranking'],strict=True):
    assert abs(a.pop('score')-b.pop('score'))<.001
assert current==saved
print("Reproduced rankings and submission digests")
PY
