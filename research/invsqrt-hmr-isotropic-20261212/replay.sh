#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
sha256sum -c SHA256SUMS
for name in solver example native build certify temporal helper_cert
do
  python "$name.py" > "$tmp/$name.json"
  diff -u "$name.json" "$tmp/$name.json"
done
sha256sum -c SHA256SUMS
if [[ "${1:-}" == full ]]; then
  for salt in '' notebook
  do
    python verify_submission_invsqrt.py tree36.kmb --salt "$salt" --shots-per-x 64 --batch-size 5376 --max-workers "${WORKERS:-7}" > "$tmp/${salt:-default}64.json"
    diff -u "${salt:-default}64.json" "$tmp/${salt:-default}64.json"
  done
fi
