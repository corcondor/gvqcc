#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++20 hold.cpp -o "$tmp/hold"
"$tmp/hold" <terminal.txt | cmp terminal_plan.txt -
python3 phase.py <terminal_plan.txt | cmp terminal_phases.txt -
echo "PASS. Recomputed both conditional products and verified the phase identities on all 64 words."
