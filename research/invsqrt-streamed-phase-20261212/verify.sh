#!/usr/bin/env bash
# Pinned unmodified verifier. All outputs go in a fresh directory.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
out=$(mktemp -d "${TMPDIR:-/tmp}/invsqrt-XXXXXXXX")
echo "Output directory $out"
verifier="$out/verify_submission_invsqrt.py"
if [[ -n "${VERIFIER:-}" ]]; then
    cp "$VERIFIER" "$verifier"
else
    curl -fsSL --retry 2 'https://raw.githubusercontent.com/Inzainos/quantum-circuit-compilation/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py' -o "$verifier"
fi
echo "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a  $verifier" | sha256sum -c -
python oracle.py fused "$out/fused" > "$out/build.json"
cmp invsqrt.kmb "$out/fused.kmb"
echo '73e37063e8fdaf071d679069bdffbe90a768bf5a9908484ecb04c270c036334b  invsqrt.kmb' | sha256sum -c -
python audit.py "$out/fused.kmb" | tee "$out/audit.json"
for salt in '' notebook; do
    python "$verifier" "$out/fused.kmb" --batch-size 2044 --shots-per-x 64 --salt "$salt" \
        --max-workers "${WORKERS:-4}" | tee "$out/${salt:-default}.json"
done
