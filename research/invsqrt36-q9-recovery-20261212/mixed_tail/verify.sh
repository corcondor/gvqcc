#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
d="$(mktemp -d)"
trap 'rm -rf "$d"' EXIT
g++ -std=c++17 -O3 ranks.cpp -o "$d/ranks"
RANKS="$d/ranks" python -B full.py | cmp - full.json
python -B patch.py | cmp - patch.json
