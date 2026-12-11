#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export EXACT_TARGET="$PWD/work/exact_target.bin"
export PYTHONPATH="$PWD/work:$PWD/orig/narrow:$PWD/orig:${KICKMIX_PATH:-}"
go(){
 local name="$1"
 export RADIX="$2" SKIP="$3" FIT="$4" RADIUS="$5" FULL="$6"
 d="results/$name"; mkdir -p "$d"
 printf '%s %s %s\n' "$RADIX" "$SKIP" "$FIT" > "$d/parameters.txt"
 printf 'radius=%s full=%s\n' "$RADIUS" "$FULL" > "$d/extra.txt"
 work/joint 30 18 10 38 40 40 2 3 3 3 >"$d/coefficients.json" 2>"$d/fit.log"
 python work/narrow.py 30 18 10 38 40 40 "$d/coefficients.json" "$d/invsqrt.kmb" >"$d/build.json"
 python orig/narrow/audit34.py "$d/invsqrt.kmb" >"$d/audit.json" 2>"$d/audit.log" || true
}
export -f go
if [[ $# != 0 ]];then go "$@"; exit;fi
xargs -P 4 -n6 bash -c 'go "$@"' arg <<'EOF'
jointedge 3333333 5421000 edges 2 0
jointwide 3333333 5421000 edges 5 0
jointalt 32332333 54210000 fold 3 0
jointfull_even 2323232323233 9876554321000 fold 5 1
joint_captrim 3333333 6432100 roots 4 0
joint_conservative 3333333 4310000 roots 2 0
EOF
