#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
sha256sum -c SHA256SUMS
check_output() {
    python "$1" > "$tmp/log"
    diff -u "$2" "$tmp/log"
    echo "$1 PASS"
}
check_output compile_path.py paths.json
check_output closure.py closure.json
check_output verify.py verification.json
check_output rank_width.py rank_width.json
check_output carry_trade.py carry_trade.json
check_output sign_certificate/check.py sign_certificate/receipt.json
check_output sign_certificate/search.py sign_certificate/witness.json
check_output sign_certificate/upper.py sign_certificate/upper.json
sha256sum -c SHA256SUMS
if [[ "${1:-}" == full ]]; then
    check_output independent.py independent.out
    for item in 'wide37_rejected.kmb wide_verify.json' 'small.kmb baseline_verify.json'; do
        read -r file receipt <<< "$item"
        python verify_submission_invsqrt.py "$file" --shots-per-x 1 --batch-size 2044 --max-workers 6 > "$tmp/verify"
        diff -u "$receipt" "$tmp/verify"
    done
fi
