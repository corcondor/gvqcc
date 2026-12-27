#!/usr/bin/env bash
# Usage: bash reproduce.sh /path/to/InvSqrt_36Q_1432_75.kmb [--search] [--verify]
set -euo pipefail
parent=$(realpath "$1")
shift
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
if [ -n "${VERIFIER:-}" ]; then file=$(realpath "$VERIFIER"); fi
cd "$tmp"
python "$here/emit.py" "$parent" "$here/winr.json" fused.kmb fused
python "$here/emit.py" "$parent" "$here/winr.json" winr.kmb hmr
python "$here/emit.py" "$parent" "$here/better.json" better.kmb plain
cmp fused.kmb "$here/fused.kmb"
cmp better.kmb "$here/better.kmb"
echo "76e9e31db6d46e7fa7e7519037097603f3a79b360c6727cc58eeba2f585b417e  winr.kmb" | sha256sum -c -
python "$here/check.py" "$parent" "$here/deg4.txt" | tee proof.json
cmp proof.json "$here/proof.json"
python "$here/check.py" "$parent" "$here/variable.txt" variable variable.bin.gz | tee variable.json
cmp variable.json "$here/variable.json"
python "$here/verify_table.py" variable.bin.gz
for option in "$@"; do
    case "$option" in
      --search)
        python "$here/capture.py" "$parent"
        python "$here/witness.py" > deg4.txt
        cmp deg4.txt "$here/deg4.txt"
        python "$here/witness.py" --variable > variable.txt
        cmp variable.txt "$here/variable.txt"
        python "$here/screen.py" > budget.json
        cmp budget.json "$here/budget.json"
        python "$here/search.py" --seed 2
        cmp search_result.json "$here/winr.json"
        ;;
      --verify)
        if [ -z "${file:-}" ]; then
            file=$tmp/verify_submission_invsqrt.py
            curl -fsSL --retry 2 'https://raw.githubusercontent.com/Inzainos/quantum-circuit-compilation/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py' -o "$file"
        fi
        echo "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a  $file" | sha256sum -c -
        for salt in "" notebook; do
            python "$file" fused.kmb --batch-size 2044 --max-workers "${WORKERS:-4}" --salt "$salt" --shots-per-x "${SHOTS:-1}"
        done
        ;;
      *) echo "Unknown option $option" >&2; exit 2;;
    esac
done
