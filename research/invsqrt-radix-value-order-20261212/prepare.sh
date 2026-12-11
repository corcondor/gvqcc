#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
pin=1a06e4adf1c79ccb8c8328e3d1fad5f5867bde99
base="https://raw.githubusercontent.com/corcondor/gvqcc/$pin/research/invsqrt-streamed-phase-20261212"
mkdir -p orig/narrow work
for f in oracle.py selectors_inv.py narrow/narrow.py narrow/faster.py narrow/short.py narrow/p.cpp narrow/coefficients.json narrow/audit34.py narrow/invsqrt.kmb; do curl -fsSL --retry 2 "$base/$f" -o "orig/$f"; done
sha256sum -c donor.sha256
python patch.py orig/narrow work
g++ -std=c++17 -O3 work/p.cpp -o work/fit
