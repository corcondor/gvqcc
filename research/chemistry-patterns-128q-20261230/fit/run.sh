#!/usr/bin/env bash
# Start from the C44/A9G3 work directory after the frontier.py and tight.py runs.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
src=$(realpath "${1:?parent fit workspace}")
if [[ -n "${3:-}" ]]; then kmb=$(realpath "$3"); else kmb=; fi
mkdir "${2:?new directory}"
cd "$2"
for f in fit.py variable.py inspect_fit.py cache.npz tight235.npz near236.npz floor0.npy path3.npy path4.npy; do
    cp "$src/$f" .
done
ln -s "$src/parent" parent
cp "$here/"*.py .
sha256sum -c - <<'SUMS'
f197ef91a19da4e20af47c9bae9c8dd211700d7429892b57c32eac248ca46ac1  tight235.npz
65a3789aa68d4c084dd2e09d5bf7267d706794f05a3696b448e15d2ebc4cf220  near236.npz
2c2875a85a34faa86163d8ae5ecb4a6ead6704f7e3f9412c416cc71f1e58194b  parent/submission.npz
SUMS
python search.py prepare 0
python search.py prepare 1
python search.py seven 1
python search.py two 0
python search.py release 0
python search.py evaluate
python cycles.py
python patterns.py
python signs.py
python unfreeze.py
python smallstep.py
if [[ -n "${kmb:-}" ]]; then
    python verify_pair.py "$kmb"
    cmp "$here/pair.json" pair.json
    python verify_free.py "$kmb"
    cmp "$here/free_pair.json" free_pair.json
fi
for f in free235 unfreeze smallstep scores cycles patterns samples signs follow0 newrm0_2 newrm1_2; do
    cmp "$here/$f.json" "$f.json"
done
