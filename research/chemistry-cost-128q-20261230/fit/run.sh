#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
src=$(realpath "${1:?extracted A9 or W15}")
here=$(cd "$(dirname "$0")" && pwd)
mkdir "${2:?new working directory}"
cd "$2"
ln -s "$src" parent
cp "$here"/*.py .
python cache.py
python solve.py
hash=$(sha256sum parent/submission.npz)
case "$hash" in
    2808bd47*)
        echo "6d8914960c833fb8ea7016ad95e2b5dbaadc99ed0bfcecf244849ace6cc699f1  first.npz" | sha256sum -c -
        sha=049affa01403b0a2a95f3ba6bda29553c57646b7d3d3269564e6ee9ae506b3f1
        ;;
    860c810a*) sha=5676344ffe756264e3304ffaf4d1a5660a314c30476fcaf8dc9cc7b2df85a752 ;;
    *) exit 1 ;;
esac
echo "$sha  result.npz" | sha256sum -c -
