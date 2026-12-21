#!/usr/bin/env bash
# Offline replay. Do not modify any of the archived receipts.
set -euo pipefail
cd "$(dirname "$0")"
root=$PWD
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/parent"
cp dfthcsos/*.kmb "$tmp/parent/"
cp History/Parent/angle_k_3.kmb "$tmp/parent/"
cp Build/Bank3/solution3.json "$tmp/"
cp Research/Bank12/seed24_12.json "$tmp/"
python -B Build/Coefficients/apply.py dfthcsos/submission.npz "$tmp/parent/submission.npz"
python -B Build/Coefficients/apply.py "$tmp/parent/submission.npz" "$tmp/check.npz"
cmp "$tmp/check.npz" dfthcsos/submission.npz
(
 cd "$tmp"
 python -B "$root/Build/Bank3/replay.py" replayed
 cmp replayed/angle_k_3.kmb "$root/dfthcsos/angle_k_3.kmb"
 cmp replayed/pc3.json "$root/Build/Bank3/pc3.json"
 python -B "$root/Research/Transfer/contract.py" > cuts.json
 cmp cuts.json "$root/Research/Transfer/cuts.json"
 python -B "$root/Research/Transfer/rectangle5.py" --jobs "${RECT_JOBS:-4}" > rectangle5.json
 cmp rectangle5.json "$root/Research/Transfer/rectangle5.json"
 python -B "$root/Research/Transfer/verify2.py" > prefix2.json
 cmp prefix2.json "$root/Research/Transfer/prefix2.json"
 python -B "$root/Research/Bank2/checks/check2.py" > result2.json
 cmp result2.json "$root/Research/Bank2/checks/result2.json"
 python -B "$root/Research/Bank2/extra/check_optional.py" > optional.json
 cmp optional.json "$root/Research/Bank2/extra/optional.json"
 PYTHONPATH="$root/Research/Transfer:${PYTHONPATH:-}" python -B "$root/Research/Bank12/bridge12.py" > report12.json
 cmp report12.json "$root/Research/Bank12/report12.json"
)
(cd Research/Bank13Local && python -B verify_local.py)
python -B Validation/exact.py dfthcsos >"$tmp/exact.json"
cmp "$tmp/exact.json" Proof/exact.json
python -B Validation/fixed.py dfthcsos >"$tmp/fixed.json"
cmp "$tmp/fixed.json" Proof/fixed.json
python -B Validation/compare.py dfthcsos Proof > "$tmp/summary.json"
cmp "$tmp/summary.json" Proof/summary.json
python -B Validation/progress.py "$tmp/parent" >"$tmp/progress.json"
cmp "$tmp/progress.json" Proof/progress.json
echo 'PASS 3126. Regenerated the circuit, checked the exact proof and matched all six archived salt reports.'
