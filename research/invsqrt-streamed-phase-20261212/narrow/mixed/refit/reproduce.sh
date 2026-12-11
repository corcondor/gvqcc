#!/usr/bin/env bash
# Run from any directory. Optional --search repeats the LP. Optional --verify
# checks the final circuit with the official script at both salts.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
if [ -n "${VERIFIER:-}" ]; then file=$(realpath "$VERIFIER"); fi
cd "$tmp"
parent=$here/../best0.kmb
echo "aaf0cbf56e8965b49ebfaf05c7ddbb4734b8c94b6da09b272abe7430f3197b7a  $parent" | sha256sum -c -
python "$here/../../audit34.py" "$parent" > before.json
cmp before.json "$here/../best0_audit.json"
python "$here/capture.py" "$parent"
python "$here/polish.py" "$parent" "$here/delta96.json" phase.kmb
cmp phase.kmb "$here/phase.kmb"
python "$here/../../audit34.py" phase.kmb | tee audit.json
cmp audit.json "$here/audit.json"
for option in "$@"; do
    case "$option" in
      --search)
        python "$here/fit.py" 96
        cmp delta96.json "$here/delta96.json"
        ;;
      --compare)
        python "$here/polish.py" "$parent" "$here/delta120.json" other.kmb
        python "$here/../../audit34.py" other.kmb > other.json
        cmp other.json "$here/audit120.json"
        ;;
      --verify)
        if [ -z "${file:-}" ]; then
            file=$tmp/verify_submission_invsqrt.py
            curl -fsSL --retry 2 'https://raw.githubusercontent.com/Inzainos/quantum-circuit-compilation/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py' -o "$file"
        fi
        echo "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a  $file" | sha256sum -c -
        for salt in "" notebook; do
            python "$file" phase.kmb --batch-size 2044 --max-workers "${WORKERS:-4}" --salt "$salt" --shots-per-x "${SHOTS:-1}"
        done
        ;;
      *) echo "Unknown option $option" >&2; exit 2;;
    esac
done
