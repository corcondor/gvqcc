#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/work:$PWD/orig/narrow:$PWD/orig:${KICKMIX_PATH:-}"
ref(){
 name="$1"; mode="$2"; d="results/${name}_${mode}"
 case "$name" in *_order) b="${name%_order}"; ORDER=$(python -c 'import json,sys; print(",".join(map(str,json.load(open(sys.argv[1]))["full_order"])))' "results/$name/order.json"); export ORDER;; *) b="$name";; esac
 read -r RADIX SKIP FIT <"results/$b/parameters.txt"; export RADIX SKIP FIT
 case "$b" in full_*) export FULL=1;; esac
 python refit_intercept.py orig/narrow/audit34.py "results/$name/invsqrt.kmb" "results/$b/coefficients.json" --mode "$mode" --out "$d"
 python work/narrow.py 30 18 10 38 40 40 "$d/coefficients.json" "$d/invsqrt.kmb" >"$d/build.json"
 python orig/narrow/audit34.py "$d/invsqrt.kmb" >"$d/audit.json" 2>"$d/audit.log" || return 0
}
export -f ref
printf '%s\n' "$@" | xargs -P 4 -n2 bash -c 'ref "$@"' lab
