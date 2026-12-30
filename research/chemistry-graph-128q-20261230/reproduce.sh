#!/usr/bin/env bash
# Run from this checkout with the official verifier on PYTHONPATH.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
base="$here/../chemistry-cost-128q-20261230"
mode=${2:-verify}
case "$mode" in verify|fit) ;; *) echo "Use verify or fit" >&2; exit 1 ;; esac
mkdir "${1:?new output directory}"
out=$(realpath "$1")
cd "$here"
sha256sum -c SHA256SUMS
echo "17bd9cfc508300730f97ab4f3ca476942b3be18b3b5afee8365b6aca802c75b7  $base/Chemistry_3013_A9R2_128Q.zip" | sha256sum -c -
python "$base/prepare.py" extract "$base/Chemistry_3013_A9R2_128Q.zip" "$out/parent"
python "$base/prepare.py" extract Chemistry_3013_A9G2_128Q.zip "$out/A9G2"
bash "$base/verify/review.sh" "$out/A9G2" "$out/A9G2" "$out/parent"
cmp "$out/A9G2_summary.json" records/A9G2_summary.json
python fit/test_exchange.py
python fit/test_graph.py
python tail/cycles.py "$out/parent" > "$out/tail.json"
cmp "$out/tail.json" tail/record.json
python selectors/selector_bound.py "$out/A9G2" > "$out/selectors.json"
cmp "$out/selectors.json" records/A9G2_selectors.json
if [ "$mode" = fit ]; then
    bash fit/run.sh "$out/parent" "$out/work"
    python "$base/prepare.py" package "$out/parent" "$out/work/final.npz" "$out/rebuilt"
    cmp "$out/rebuilt.zip" Chemistry_3013_A9G2_128Q.zip
    python "$base/prepare.py" package "$out/parent" "$out/work/intermediate.npz" "$out/A9G1"
    bash "$base/verify/review.sh" "$out/A9G1" "$out/A9G1" "$out/parent"
    cmp "$out/A9G1_summary.json" records/A9G1_summary.json
    cmp "$out/work/assignment.json" records/A9G2_assignment.json
    cmp "$out/work/graph.json" records/A9G2_graph.json
fi
