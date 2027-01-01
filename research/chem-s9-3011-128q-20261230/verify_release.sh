#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
(cd "$here"; sha256sum -c SHA256SUMS --quiet)
mkdir "${1:?give a new empty working directory name}"
cd "$1"
python "$here/unzip_s9.py" "$here/Chemistry_3011_S9_128Q.zip" S9
python "$here/validate_release.py" "$here/Chemistry_3011_S9R_128Q.zip" S9 "$here/records/S9R" S9R
for cand in S9 S9R; do
    bash "$here/audit/review.sh" S9 "$cand" records/"$cand"
    cmp "records/${cand}_exact.json" "$here/records/${cand}_exact.json"
    cmp "records/${cand}_domains.json" "$here/records/${cand}_domains.json"
    python - "$cand" "$here" <<'PY'
import sys,json,math
from pathlib import Path
if not __debug__:raise SystemExit("Use Python without -O")
for salt in ("default", "notebook"):
    name=Path('records')/(sys.argv[1]+'_'+salt+'.json')
    actual=json.loads(name.read_bytes())
    reference=json.loads((sys.argv[2]/name).read_bytes())
    for k in ('submission_sha256','num_qubits','toffoli_count','resources','verified_shots','status'):
        assert actual[k]==reference[k], k
    assert abs(actual['score']-reference['score'])<.001
    for k in reference['metrics']:
        assert math.isclose(actual['metrics'][k],reference['metrics'][k],abs_tol=2e-10,rel_tol=0), k
PY
done
python "$here/check_source.py" records/S9
python "$here/audit/witness.py" S9R > records/witness.log
cmp records/witness.log "$here/records/witness.log"
echo "Published records matched. The arbitrary XOR counterexample was also reproduced."
