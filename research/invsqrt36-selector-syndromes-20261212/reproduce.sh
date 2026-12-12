#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=reverse
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp -r . "$d/work"
cd "$d/work"
sha256sum --quiet -c SHA256SUMS
case "${1:-proof}" in
 proof)
  python double.py | diff - double.log
  python domain.py | diff - domain.log
  python distribution.py | diff - distribution.json
  python certify.py double36.kmb
  python costs.py --public |diff - cost.json
  ;;
 audit)
  python costs.py|diff - all_costs.json
  python certify.py|diff - certify.log
  ;;
 switches)
  python network.py |diff - network.log
  python topo.py |diff - topo.log
  for n in shorter multi triple;do
   g++ -std=c++17 -O3 "$n.cpp" -o "$n"
   python multi.py "./$n" >"$n.out" 2>"$n.stderr"
   diff "$n.out" "$n.jsonl"
   diff "$n.stderr" "$n.log"
  done
  python lowrank.py|diff - lowrank.log
  g++ -std=c++17 -O3 spaces.cpp -o spaces
  python spaces.py|diff - spaces.log
  ;;
 generate)
  for t in build split two revised distant double batch recover;do
   python "$t.py" |diff - "$t.log"
  done
  ;;
 local)
  for t in stages;do python "$t.py" base/witness.json |diff - orders.log;done
  python physical.py|diff - places.log
  for t in joint overlap mutual uncommon xor_cut xor_debt ambient;do
   python "$t.py"|diff - "$t.log"
  done
  ;;
 ten)
  g++ -O3 -std=c++17 quart.cpp -o quart
  python -u ten.py |diff - ten_final.log
  ;;
 coefficient) bash coefficient/run.sh ../flex36.kmb ;;
 verify|verify-all)
  names=(double36)
  if [[ "$1" == verify-all ]]; then names=(delay36 split36 orbit30_739 distant36 double36);fi
  for name in "${names[@]}";do
   case "$name" in
    double36) workers=7; pre=double_;;
    delay36) workers=8; pre=;;
    split36) workers=6; pre=split_;;
    orbit30_739) workers=8; pre=orbit_;;
    distant36) workers=8; pre=far_;;
   esac
   for salt in '' notebook;do
    python verify_submission_invsqrt.py "$name.kmb" --salt "$salt" --batch-size 5376 --max-workers "$workers" --shots-per-x 64 |diff - "${pre}${salt:-default}64.json"
   done
  done
  ;;
 *) echo 'usage: bash reproduce.sh proof|audit|switches|generate|local|ten|coefficient|verify|verify-all';exit 2;;
esac
sha256sum --quiet -c SHA256SUMS
echo PASS
