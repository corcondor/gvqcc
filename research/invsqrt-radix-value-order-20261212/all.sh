#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/work:$PWD/orig/narrow:$PWD/orig:${KICKMIX_PATH:-}"
all(){
 src="results/$1"; dst="results/$1_all"; mkdir -p "$dst"
 read -r RADIX SKIP FIT <"$src/parameters.txt"; export RADIX SKIP FIT
 case "$1" in full_*) export FULL=1;; esac
 python all_stages.py "$src/coefficients.json" --out "$dst/order.json"
 for k in C B R Q; do
  v=$(python -c 'import json,sys; print(",".join(map(str,json.load(open(sys.argv[1]))[sys.argv[2]])))' "$dst/order.json" "$k")
  s="${k}ORDER"; if [[ $k == R ]]; then s=ORDER; fi
  if [[ -n $v ]]; then export "$s=$v"; fi
 done
 python work/narrow.py 30 18 10 38 40 40 "$src/coefficients.json" "$dst/invsqrt.kmb" >"$dst/build.json"
 python orig/narrow/audit34.py "$dst/invsqrt.kmb" >"$dst/audit.json" 2>"$dst/audit.log" || return 0
}
export -f all
printf '%s\n' "$@" | xargs -P 3 -n1 bash -c 'all "$@"' lab
