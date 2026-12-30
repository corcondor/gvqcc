#!/usr/bin/env bash
# Optional numerical reproduction, separate from KMB replay.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")"/.. && pwd)
base=$(realpath "${3:-$here/../chemistry-c44-128q-20261230}")
src=$(realpath "${1:?A9G3 submission.npz}")
export PYTHONPATH="$base/angles:$here/circuit${PYTHONPATH:+:$PYTHONPATH}"
mkdir "${2:?new directory}"
cd "$2"
python -m zipfile -e "$base/inputs.zip" inputs
python -m zipfile -e "$base/Chemistry_C44_A3_128Q.zip" A3
echo "2c2875a85a34faa86163d8ae5ecb4a6ead6704f7e3f9412c416cc71f1e58194b  $src" | sha256sum -c -
echo 'e2de06199c1caefa747dfeacba4c151758acb756c43d5956d571ca64af589ccd  A3/submission.npz' | sha256sum -c -
mkdir relax deeper deep2 deep3 joint
(
  cd relax
  ln -s ../A3 parent
  cp "$base/fit/"{variable,fit,cache}.py "$base/angles/sweep.py" "$here/relax/"{resume,adjust}.py .
  python cache.py
  for branch in 0 1; do python resume.py "$branch"; done
  python adjust.py
)
stage() (
  cd "$1"
  ln -s "$src" parent.npz
  ln -s ../inputs/candidate.npz prior.npz
  python "$here/angles/reangle.py" "$2" "$3"
)
stage deeper ../relax/branch1_2.npz 7
stage deep2 ../deeper/reangle6.npz 15
stage deep3 ../deep2/reangle14.npz 40
(
  cd joint
  mkdir parent
  ln -s ../../deeper/reangle6.npz parent/submission.npz
  cp ../relax/{cache,variable,fit,adjust,sweep}.py "$here/relax/joint.py" "$here/circuit/gauge.py" .
  python cache.py
  python joint.py
)
for s in deeper deep2 deep3; do cmp "$s/reangle.json" "$here/relax/$s.json"; done
cmp joint/joint.json "$here/relax/joint.json"
cmp relax/adjusted.json "$here/relax/adjusted.json"
