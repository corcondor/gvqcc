#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
root="$(cd "$(dirname "$0")" && pwd)"
temp="$(mktemp -d)"
trap 'rm -rf "$temp"' EXIT
cd "$temp"
for f in endpoint relabel lift share hidden gap joint two; do
  python "$root/pair/$f.py" | cmp - "$root/pair/$f.json"
done
echo 'PASS. Two-row exit, carry decompositions, phase sharing.'
for f in bound coupled; do
  python "$root/pair_bound/$f.py" | cmp - "$root/pair_bound/$f.json"
done
python "$root/pair_tail/relations.py" | cmp - "$root/pair_tail/relations.json"
echo 'PASS. Endpoints and restricted tail proof.'
python "$root/wave/build_wave.py" | cmp - "$root/wave/receipt.json"
cmp wave36.kmb "$root/wave/wave36.kmb"
echo 'PASS. Two-row KMB and arbitrary measurement histories.'
for f in prune wavefront; do
  python "$root/wave/$f.py" 14 6 | cmp - "$root/wave/$f.json"
  echo "PASS. $f."
done
