#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
ref="$(cd "$1" && pwd)"
mkdir -p "$2"
cd "$2"
export PYTHONPATH="$ref:$(dirname "$here")/profile-dispatch:$(dirname "$here")"
export OPENBLAS_NUM_THREADS=1
python "$here/norm_phase.py" shared_norm886.kmb
python "$here/fiber_guard.py" fiber_guard878.kmb
sha256sum -c "$here/KMB_SHA256SUMS"
python "$here/check_norm.py" shared_norm886.kmb norm-native.jsonl "${@:3}"
python "$here/check_norm.py" fiber_guard878.kmb norm-guarded-native.jsonl --exact-guard "${@:3}"
python "$here/independent_norm.py" shared_norm886.kmb norm-native.jsonl "${@:3}" > norm-independent.jsonl
python "$here/independent_norm.py" fiber_guard878.kmb norm-guarded-native.jsonl "${@:3}" > norm-guarded-independent.jsonl
python "$here/anchor_collision.py" > anchor_collision.json
python "$here/score_and_precision.py" > score_and_precision.json
python "$here/invsqrt_coefficients.py" > invsqrt_coefficients.json
