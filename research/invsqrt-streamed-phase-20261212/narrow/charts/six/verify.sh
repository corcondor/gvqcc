#!/usr/bin/env bash
set -eu -o pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
tmpdir=$(mktemp -d)
echo "Rebuilding under $tmpdir"
mkdir -p "$tmpdir"/{six/receipts,joint}
cp ../joint/{fit_0_159.json,joint.kmb,result.json} "$tmpdir/joint"
cp -R coeff bound.py fit.py check_bound.py emit.py parity_audit.py "$tmpdir/six/"
if [[ "${1:-}" == "--refit" ]]; then
  python fit.py 0 3 shared 158 --focus --out "$tmpdir/six/coeff"
  python fit.py 3 3 shared 152 --focus --out "$tmpdir/six/coeff"
  python fit.py 0 6 shared 269 --focus --out "$tmpdir/six/coeff"
  python fit.py 0 6 plain 281 --focus --out "$tmpdir/six/coeff"
  python fit.py 0 6 shared 264 --out "$tmpdir/six/coeff"
  for f in coeff/*.json; do cmp "$f" "$tmpdir/six/$f"; done
fi
(cd "$tmpdir/six" && python bound.py >bounds.json && python check_bound.py && python emit.py)
for f in *.kmb results.json bounds.json receipts/*.json; do cmp "$f" "$tmpdir/six/$f"; done
echo "KMB, audits, comparison and lower bounds match."
