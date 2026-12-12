#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp -r . "$d/work"
cd "$d/work"
sha256sum -c CIRCUITS.sha256
case "${1:-proof}" in
 proof)
  python fixdata/check_layout.py | diff - fixdata/layout.log
  python stage.py | diff - stage.log
  python eliminate.py | diff - eliminate.log
  python local.py | diff - local.log
  sha256sum -c LOCAL.sha256
  python checks.py | diff - cost.json
  python crossing.py | diff - crossing.log
  for f in sibling debt reverse_bound multishare thirteen; do
    python "reverse/$f.py" base/witness.json | diff - "reverse/$f.log"
  done
  ;;
 search)
  python donors.py |diff - donors.log
  python joint.py |diff - joint.log
  python before.py |diff - before.log
  python checks.py |diff - cost.json
  ;;
 extra)
  python persist/persistent.py base |diff - persist/persistent.log
  python swap3/swap_bound.py |diff - swap3/swap_bound.log
  python swap3/permutation.py |diff - swap3/permutation.log
  ;;
 *) exit 1;;
esac
echo "PASS ${1:-proof}"
