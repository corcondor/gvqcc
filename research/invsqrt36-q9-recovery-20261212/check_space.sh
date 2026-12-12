#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
root="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
python "$root/longadder/long.py" | cmp - "$root/longadder/long37.json"
cmp "$root/longadder/long37.kmb" long37.kmb
for f in fibre witness; do
  python "$root/longadder/$f.py" | cmp - "$root/longadder/$f.json"
done
echo 'PASS. Ten windows on a shared extra line and counterexamples.'
python "$root/collisions/scan.py" | cmp - "$root/collisions/result.json"
echo 'PASS. All-input occupancy and injectivity.'
for f in transport cubic; do
  python "$root/space/$f.py" | cmp - "$root/space/$f.json"
  echo "PASS. $f."
done
python "$root/joint/obstruction.py" | cmp - "$root/joint/obstruction.json"
python "$root/joint/three.py" | cmp - "$root/joint/three.json"
python "$root/joint/boundary.py" | cmp - "$root/joint/boundary.json"
python "$root/joint/joint.py" | cmp - "$root/joint/joint.json"
cmp "$root/joint/joint36.kmb" joint36.kmb
echo 'PASS. Mixed q10/q33 restoration and lower bound.'
