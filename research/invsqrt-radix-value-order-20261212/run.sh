#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/work:$PWD/orig/narrow:$PWD/orig:${KICKMIX_PATH:-}"
export OPENBLAS_NUM_THREADS=1
run(){
 name="$1"; d="results/$name"; mkdir -p "$d"
 export RADIX="$2" SKIP="$3" FIT="$4"
 printf '%s %s %s\n' "$RADIX" "$SKIP" "$FIT" >"$d/parameters.txt"
 work/fit 30 18 10 38 40 40 2 3 3 3 >"$d/coefficients.json" 2>"$d/fit.log"
 python work/narrow.py 30 18 10 38 40 40 "$d/coefficients.json" "$d/invsqrt.kmb" >"$d/build.json"
 python orig/narrow/audit34.py "$d/invsqrt.kmb" >"$d/audit.json" 2>"$d/audit.log" || return 0
}
export -f run
if [ "$#" -gt 0 ]; then run "$@"; exit; fi
cat >variant_parameters.txt <<'EOF'
control 3333333 5421000 fold
roots 3333333 5421000 roots
edges 3333333 5421000 edges
high2 33333322 54210000 fold
low2 22333333 54210000 roots
alternating 32332333 54210000 fold
alternatingroots 32332333 54210000 roots
middle2 33223333 54210000 edges
many2 232332233 542100000 fold
midrough 32332333 65432100 fold
balanced 33323332 54321000 roots
hightrim 33333322 65432100 edges
EOF
xargs -P 5 -n4 bash -c 'run "$@"' lab <variant_parameters.txt
