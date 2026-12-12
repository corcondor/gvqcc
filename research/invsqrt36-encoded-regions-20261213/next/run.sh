#!/usr/bin/env bash
# Run in a temporary copy so that git-tracked circuit files and receipts stay intact.
set -euo pipefail
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp -R . "$d/"
cd "$d"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-3}
python -c 'assert __debug__, "Python assertions are required"'
replay() {
    local receipt="$1"
    shift
    echo "Replaying $receipt"
    python "$@" > fresh.json
    cmp "$receipt" fresh.json
}
if [[ "${1:-all}" != side ]]; then
    g++ -O3 -std=c++17 -fPIC -shared differences.cpp -o diff.so
    g++ -O3 -std=c++17 -fPIC -shared subgroup.cpp -o group.so
    g++ -O3 -std=c++17 -fPIC -shared coset.cpp -o coset.so
    g++ -O3 -std=c++17 delay/dual.cpp -o dual
    replay replay_long.json long.py
    replay union24.json union24.py
    replay spans.json spans.py
    replay hull.json hull.py
    replay decode.json decode.py
    replay decoded8.json compile8.py
    replay cubic22.json cubic22.py
    replay last14.json last14.py
    replay certify300.json certify300.py
    replay history.json history.py
fi
if [[ "${1:-all}" != spans ]]; then
    replay prefix_selector.json prefix_selector.py early36.kmb
    replay prefix_13.json prefix_13.py prefix_selector.json
    replay peel.json peel_validate.py early36.kmb prefix_13.json
    (cd late_fold && replay receipt.json folded.py .. && replay exhaust.json exhaust.py ..)
    (cd delay && python check.py && g++ -std=c++17 -O3 dual.cpp -o dual && replay ranks.json check.py --rank)
    (cd planes && python plane_certificate.py ../early36.kmb ../base > fresh.json && python - <<'PY'
import json
def stable(f):
    t=json.load(open(f))
    for item in t['tests']:item.pop('max_shifts_checked')
    return t
assert stable('fresh.json')==stable('plane_certificate.json')
PY
    )
fi
echo 'PASS'
