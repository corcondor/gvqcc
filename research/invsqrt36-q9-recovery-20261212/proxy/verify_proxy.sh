#!/usr/bin/env bash
# Run from any directory. Preserve all stored research files.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
here="$(cd "$(dirname "$0")" && pwd)"
temp="$(mktemp -d)"
trap 'rm -rf "$temp"' EXIT
cd "$temp"
python "$here/proxy_bound.py" > bound.json
cmp bound.json "$here/bound.json"
python "$here/build_proxy.py" > proof.json
cmp proof.json "$here/proof.json"
cmp proxy36.kmb "$here/proxy36.kmb"
