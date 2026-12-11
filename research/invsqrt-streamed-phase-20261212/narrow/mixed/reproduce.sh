#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/..:$PWD/../..${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
file=
tmp=$(mktemp -d "${TMPDIR:-/tmp}/mixed-invsqrt-XXXXXXXX")
echo "Outputs in $tmp"
if [[ ${1:-} == --screen ]]; then
  g++ -O3 -std=c++17 scan.cpp -o "$tmp/scan"
  table() { tr -d '[]' < ../coefficients.json | tr ',' ' '; }
  table | "$tmp/scan" all > "$tmp/results.txt"
  awk '$4==0' "$tmp/results.txt" | sort -nk3,3 -k5,5nr > "$tmp/feasible.txt"
  shortlist() {
    table
    echo 2323323233232
    head -n "$1" "$tmp/feasible.txt" | cut -d' ' -f1
  }
  shortlist 20 | "$tmp/scan" tune > "$tmp/tuned.txt"
  shortlist 10 | "$tmp/scan" lower > "$tmp/lower.txt"
  wc -l "$tmp"/*.txt
  (cd "$tmp" && sha256sum results.txt tuned.txt lower.txt) > "$tmp/screen.sha256"
  cmp "$tmp/screen.sha256" screen.sha256
  exit 0
fi
if [[ ${1:-} == --verify ]]; then
  file="$tmp/verify_submission_invsqrt.py"
  if [[ -n "${VERIFIER:-}" ]]; then
    cp "$VERIFIER" "$file"
  else
    curl -fsSL --retry 2 'https://raw.githubusercontent.com/Inzainos/quantum-circuit-compilation/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py' -o "$file"
  fi
  echo "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a  $file" | sha256sum -c -
elif [[ $# -gt 0 ]]; then
  echo 'Usage: bash reproduce.sh [--screen|--verify]' >&2
  exit 2
fi
g++ -O3 -std=c++17 fit.cpp -o "$tmp/fit"
rebuild() {
  local name=$1 sequence=$2 cuts=$3
  "$tmp/fit" "$sequence" "$cuts" > "$tmp/$name.json"
  cmp "$tmp/$name.json" "$name.json"
  python mixed.py "$sequence" "$cuts" "$tmp/$name.json" "$tmp/$name.kmb" > "$tmp/${name}_build.json"
  cmp "$tmp/${name}_build.json" "${name}_build.json"
  cmp "$tmp/$name.kmb" "$name.kmb"
  sha256sum "$tmp/$name.kmb"
  if [[ -n "${file:-}" ]]; then
    python "$file" "$tmp/$name.kmb" --batch-size 2044 --shots-per-x 1 --max-workers "${WORKERS:-2}" | tee "$tmp/${name}_official.json"
    python - "$tmp/${name}_official.json" "${name}_official.json" <<'CHECK'
import json, sys
a, b = [json.load(open(p)) for p in sys.argv[1:]]
if a != b or a['status'] != 'PASS':
    raise SystemExit('Verifier record mismatch')
CHECK
  fi
}
rebuild best0 2222232333333 BA98765421000
rebuild user3 2323323233232 CB98664210000
rebuild user_opt 2323323233232 BA98654210000
