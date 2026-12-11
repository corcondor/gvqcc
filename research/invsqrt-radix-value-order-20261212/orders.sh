#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/work:$PWD/orig/narrow:$PWD/orig:${KICKMIX_PATH:-}"
ord(){
 src="results/$1"; dst="results/$1_order"; mkdir -p "$dst"
 if [ -f "$src/parameters.txt" ];then read -r RADIX SKIP FIT <"$src/parameters.txt"; export RADIX SKIP FIT;fi
 python order_search.py "$src/coefficients.json" --out "$dst/order.json"
 ORDER=$(python -c 'import json,sys; print(",".join(map(str,json.load(open(sys.argv[1]))["full_order"])))' "$dst/order.json"); export ORDER
 python work/narrow.py 30 18 10 38 40 40 "$src/coefficients.json" "$dst/invsqrt.kmb" >"$dst/build.json"
 python orig/narrow/audit34.py "$dst/invsqrt.kmb" >"$dst/audit.json" 2>"$dst/audit.log" || return 0
}
export -f ord
printf '%s\n' "$@" | xargs -P 4 -n1 bash -c 'ord "$@"' lab
