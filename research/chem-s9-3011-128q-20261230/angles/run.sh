#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
src=$(realpath "${1:?S9R directory}")
mkdir "${2:?fresh directory name}"
cd "$2"
ln -s "$src" S9R
echo "19a8a9a0472095760d13ef99cff8a0a2ea3ba3f7dbdb2b95fa3806698b57202a  S9R/submission.npz" | sha256sum -c -
for py in cache one two hits; do
    python "$here/$py.py" > "$py.log"
done
python "$here/check.py" > checks.json
head -12 checks.json
python "$here/partial.py" > partial.json
tail -9 partial.json
