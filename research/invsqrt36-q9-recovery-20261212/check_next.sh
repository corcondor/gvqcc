#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
root="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$root"
python next_scores.py > "$tmp/next_scores.json"
cmp next_scores.json "$tmp/next_scores.json"
cd "$tmp"
for item in 'compact short_equivalence' 'shorter shorter_equivalence' 'carry_spaces audit' 'fuse fusion'; do
  read -r script receipt <<< "$item"
  python "$root/adders/$script.py" > "$receipt.json"
  cmp "$receipt.json" "$root/adders/$receipt.json"
done
for f in short.kmb shorter.kmb; do cmp "$root/adders/$f" "$f"; done
python "$root/direct/direct.py" > eq.json
cmp eq.json "$root/direct/eq.json"
cmp direct36.kmb "$root/direct/direct36.kmb"
echo 'PASS. Three binary reconstructions, equivalences, carry spaces, branch fusion and receipts.'
for file in degree_tail phase_branch; do
  python "$root/tail/$file.py" "$root/projection/early36.kmb" "$root/base" > "$file.json"
  cmp "$file.json" "$root/tail/$file.json"
done
echo 'PASS. Tail and branch restrictions.'
python "$root/quartic/quartic.py" | cmp - "$root/quartic/result.json"
echo "PASS. Six quartic restrictions."
for d in 0 1; do
  export DIRECT="$d"
  for f in certificate pairs guard branch; do
    python "$root/dual/$f.py" > "$f.log"
    echo "PASS. DIRECT=$d, $f."
  done
done
