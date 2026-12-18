#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
verifier=$(realpath "$1")
circuit=$(realpath "$2")
mkdir "$3"
cd "$3"
printf '%s  %s\n' ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a "$verifier" | sha256sum -c -
pids=()
for salt in '' notebook-verification;do
  python "$verifier" "$circuit" --shots-per-x 64 --max-workers "${4:-6}" --salt "$salt" > "${salt:-default}.json" 2>"${salt:-default}.err" &
  pids+=($!)
done
rc=0
for pid in "${pids[@]}";do wait "$pid" || rc=1; done
if ((rc));then cat ./*.err >&2;exit 1;fi
python - "$circuit" <<'PY'
import hashlib,sys,json,pathlib
digest=hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest()
for salt in ['default','notebook-verification']:
 data=json.load(open(salt+'.json'))
 assert data['status']=='PASS' and data['verified_shots']==3133452*64
 assert data['circuit_sha256']==digest and data['num_qubits']==36 and data['rotation_count']==33
 print(salt, data['toffoli_count'], data['score'], data['status'])
PY
