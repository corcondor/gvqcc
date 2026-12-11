#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
./prepare.sh
bash run.sh edges 3333333 5421000 edges
bash all.sh edges
echo '3199444d4016caf6b077b78e63b380ceacdbae00769011e7e86c9010410cd8c6  results/edges_all/invsqrt.kmb' | sha256sum -c -
