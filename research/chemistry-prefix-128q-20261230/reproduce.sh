#!/usr/bin/env bash
# The two siblings are part of the same PR. Run with the official verifier on PYTHONPATH.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
base="$here/../chemistry-cost-128q-20261230"
parent="$here/../chemistry-graph-128q-20261230/Chemistry_3013_A9G2_128Q.zip"
mode=${2:-verify}
case "$mode" in verify|fit|prefix|rank|all) ;; *) echo "Use verify, fit, prefix, rank or all" >&2; exit 1 ;; esac
mkdir "${1:?new output directory}"
out=$(realpath "$1")
cd "$here"
sha256sum -c SHA256SUMS
echo "04611134bed7a4b35c67a6e9d4e82bd2c7cd4e45edeb265f73a5231a70abda80  $parent" | sha256sum -c -
python "$base/prepare.py" extract "$parent" "$out/parent"
if [[ "$mode" = verify || "$mode" = all ]]; then
    python "$base/prepare.py" extract Chemistry_3013_A9G3_128Q.zip "$out/A9G3"
    bash "$base/verify/review.sh" "$out/A9G3" "$out/A9G3" "$out/parent"
    cmp "$out/A9G3_summary.json" records/A9G3_summary.json
    python fit/test_spectral.py
    python rank/costs.py > "$out/costs.json"
    cmp "$out/costs.json" rank/costs.json
    mkdir "$out/bounds"
    (cd "$out/bounds"
        ln -s "$out/parent" parent
        python "$here/fit/cache.py"
        python "$here/fit/bound.py" > spectral.json
        cmp spectral.json "$here/fit/spectral.json")
fi
if [[ "$mode" = fit || "$mode" = all ]]; then
    bash fit/run.sh "$out/parent" "$out/work"
    python "$base/prepare.py" package "$out/parent" "$out/work/final.npz" "$out/rebuilt"
    cmp "$out/rebuilt.zip" Chemistry_3013_A9G3_128Q.zip
    cmp "$out/work/assignment.json" records/A9G3_assignment.json
    cmp "$out/work/graph.json" records/A9G3_graph.json
    cmp "$out/work/spectral.json" fit/spectral.json
fi
if [[ "$mode" = prefix || "$mode" = all ]]; then
    cp -r prefix "$out/prefix"
    (cd "$out/prefix"
        g++ -std=c++17 -O3 distance.cpp -o distance
        python free.py "$out/parent" > observed.json
        cmp record.json observed.json
        python next.py "$out/parent" > observed-second.json
        cmp second.json observed-second.json
        python third.py "$out/parent" > observed-third.json
        cmp third.json observed-third.json
        g++ -std=c++17 -O3 distance8.cpp -o distance8
        python extend.py "$out/parent" > observed-extended.json
        cmp extended.json observed-extended.json
        python extra_control.py "$out/parent" > observed-extra.json
        cmp extra_control.json observed-extra.json
        python bank0.py "$out/parent" > observed-bank0.json
        cmp bank0.json observed-bank0.json)
    bash rewire/replay.sh "$out/parent"
fi
if [[ "$mode" = rank || "$mode" = all ]]; then
    bash rank/run.sh "$out/parent" "$out/rank"
fi
echo "Verified $mode."
