#!/usr/bin/env bash
# Refit one supplied parent, then inspect all reported checkpoints independently.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
source_npz=$(realpath "${1:?input NPZ}")
hash=$(sha256sum "$source_npz" | cut -d' ' -f1)
case "$hash" in
  2c2875a85a34faa86163d8ae5ecb4a6ead6704f7e3f9412c416cc71f1e58194b)
    case_id=a9g3
    checkpoints=(path3.npz path6.npz floor0.npz) ;;
  b6008b245aeac1335a080a99cff29c5d69937fce252356990fb4272736dd596d)
    case_id=candidate
    checkpoints=(fixed.npz fit0.npz r0base.npz r0news0.npz r0news1.npz r0news2.npz) ;;
  f2662e7b0c7b7bf58fbaf67b45290baeaf489c36da93a40799f8a7c04c0886a6)
    case_id=4554
    checkpoints=(startnews0.npz alte0.npz alte1.npz alte2.npz) ;;
  *) echo "Unknown source NPZ $hash" >&2; exit 2 ;;
esac
mkdir "${2:?new output directory}"
cd "$2"
cp "$here"/*.py .
mkdir parent
ln -s "$source_npz" parent/submission.npz
python cache.py
case "$case_id" in
  a9g3) python reduced.py; python a9g3.py; python floor.py ;;
  candidate) python variable.py ;;
  4554) python alt.py ;;
esac
python inspect_fit.py "${checkpoints[@]}" > "$case_id.json"
cat "$case_id.json"
cmp "$here/$case_id.json" "$case_id.json"
