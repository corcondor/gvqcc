#!/usr/bin/env bash
# Requires native FeMoCo package, Numpy/SciPy. Leave out the fifth argument if the prior study is adjacent.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
parent=$(realpath "${1:?A9G3 submission.npz}")
rank=$(realpath "${2:?prior rank work folder}")
prior=$(realpath "${3:?candidate.npz from the C44 inputs.zip}")
base=$(realpath "${5:-$here/../../chemistry-c44-128q-20261230/angles}")
export PYTHONPATH="$base${PYTHONPATH:+:$PYTHONPATH}"
mkdir "${4:?empty workspace}"
cd "$4"
ln -s "$parent" parent.npz
ln -s "$rank" rank
ln -s "$prior" prior.npz
echo "2c2875a85a34faa86163d8ae5ecb4a6ead6704f7e3f9412c416cc71f1e58194b  parent.npz" | sha256sum -c -
python "$here/seed.py" parent.npz rank prior.npz
python "$here/prune.py" 14000 pair 1.2,1.2,1.2,1.2,1.2,1.2,1.2,1.2,1.2,1.2,1.2,1.2,1.2,1.2
python "$here/prune.py" 18000 pair 1,1,1,2,2,2,2,2.5,2.5,2.5,2.5,3,3,3,3,3,3,3
python "$here/score.py" score.json trial14000_pair_1{1,2,3}.npz trial18000_pair_{9,14,17}.npz
python "$here/gap.py" trial18000_pair_9.npz,4.21,cut9,6e-7 trial18000_pair_17.npz,4.25,cut17,6e-7 trial14000_pair_13.npz,4.305,cut13,8e-8
python "$here/trim.py" trim.json fit_trial14000_pair_12.npz fit_trial14000_pair_13.npz extra_cut9.npz extra_cut17.npz
python "$here/trim.py" trim13.json extra_cut13.npz
python "$here/check.py" score.json cut9.json cut17.json cut13.json trim.json trim13.json
