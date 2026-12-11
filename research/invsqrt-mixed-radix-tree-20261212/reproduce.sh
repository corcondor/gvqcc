#!/usr/bin/env bash
# Run from this directory. The reference KMB, plan and receipts remain untouched.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
mkdir -p cache
g++ -O3 -std=c++17 -march=native -ffp-contract=off fit.cpp -o fit
python build.py cache/order 223323333333 LKJIGFECBAAA 233 3 0
cmp before_tree.tbl cache/fc60e841f33e0dd27ceaace148b6bc20c646c71e4b1d1a111c2168c43d7d36c6.tbl
python - <<'PY'
import json
from pathlib import Path
from schedule import optimize
from tree34 import correct
table, plan = correct('before_tree.tbl', 'cache/order.kmb', 5.4)
p = Path('cache/order_5.4.plan.json')
p.write_text(json.dumps(plan, indent=2)+'\n')
assert p.read_bytes() == Path('winner.plan.json').read_bytes()
order = optimize('223323333333', table)
assert order == json.loads(Path('results/order_6_schedule.json').read_text())
PY
python final.py order_5.4
cmp cache/final.kmb invsqrt.kmb
python verify_plan.py > cache/audit.json
cmp cache/audit.json verification/audit.json
sha256sum invsqrt.kmb
