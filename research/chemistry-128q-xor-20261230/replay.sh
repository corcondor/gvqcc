#!/bin/bash
# Check the two bundled families and rebuild every circuit from the PR 708 parent.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
parent=$(realpath "${1:?expected extracted PR 708 directory}")
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
unzip -q Chemistry_3052_reachable_128Q.zip -d "$tmp/new"
unzip -q Chemistry_3479_strict_128Q.zip -d "$tmp/strict"
echo "d21e15b3d4ee11b0f40f8534a8037cf2887e57be07b177f383bbc22175e51c7e  $parent/submission.npz" | sha256sum -c -
for k in {0..14}; do
    cmp "$parent/angle_k_$k.kmb" "$tmp/new/angle_k_$k.kmb"
done
cmp "$tmp/new/submission.npz" "$tmp/strict/submission.npz"
python arbitrary.py "$parent" "$tmp/generated"
cmp "$tmp/generated/light.json" records/light.json
mv "$tmp/generated/light.json" "$tmp/light.json"
python light_check.py "$parent" "$tmp/generated" > "$tmp/light_check.json"
cmp release_check.json "$tmp/light_check.json"
python synthesize.py "$parent" "$tmp/generated"
cp "$tmp/new/submission.npz" "$tmp/generated/"
diff -qr "$tmp/strict" "$tmp/generated"
python witness.py "$tmp/new" "$tmp/strict" > "$tmp/witness.log"
cmp records/witness.log "$tmp/witness.log"
for v in new strict; do
    python check.py "$tmp/$v" "records/$v"
    python exact.py "$tmp/$v" > "$tmp/${v}_exact.json"
    cmp "records/${v}_exact.json" "$tmp/${v}_exact.json"
    args=()
    if [ "$v" = strict ]; then args=(--require-all); fi
    python domains.py "$tmp/$v" "${args[@]}" > "$tmp/${v}_domains.json"
    cmp "records/${v}_domains.json" "$tmp/${v}_domains.json"
    if [ "${OFFICIAL:-0}" = 1 ]; then
        python -m dfthcsos.verify "$tmp/$v" --shots-per-address 64 > "$tmp/${v}_default.json"
        python -m dfthcsos.verify "$tmp/$v" --shots-per-address 64 --salt notebook-verification > "$tmp/${v}_notebook.json"
        python check.py "$tmp/$v" "$tmp/$v"
        python - "$v" "$tmp" <<'PY'
import json, sys
from pathlib import Path
for salt in ("default", "notebook"):
    name = f"{sys.argv[1]}_{salt}.json"
    if json.loads((Path(sys.argv[2])/name).read_text()) != json.loads((Path("records")/name).read_text()):
        raise SystemExit(f"official report changed: {name}")
PY
    fi
done
echo 'PASS: reproduced both families, including the known counterexamples in the 3052 family.'
