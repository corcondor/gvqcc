#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
src="$(cd "$1" && pwd)"
dest="$2"
mkdir -p "$dest"
cp "$src"/{best,base,reference,parentstate}.npz "$dest"
cp "$src"/{finish,split,metric,hmodel,gaps,rectangles,transport,ritz}.py "$dest"
cp "$(dirname "$0")"/{deep.py,inputs.sha256} "$dest"
cd "$dest"
sha256sum -c inputs.sha256
python -u ritz.py reference.npz best.npz A 10 334 4.e-9 .001 8.e-6 1.e-13 .00004 .00000008 7.e-10 .00000035
python -u deep.py reference.npz A9.npz B 3 298 3.e-9 .001 6.e-6 1.e-13 .00004 .00000008 7.e-10 .00000046 A{4..8}.npz
