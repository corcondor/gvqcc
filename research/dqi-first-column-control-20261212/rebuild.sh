#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./setup.sh
run_case(){
    case "$1" in
      base) gen=phase.py; key='' ;;
      lazy) gen=tower.py; key='lazy_' ;;
      wr) gen=wr.py; key='wr_' ;;
      *) exit 2 ;;
    esac
    (cd next/phase && python "$gen")
    (
       cd next/root
       if [ -z "$key" ]; then python decoder.py; else python improved.py "$1"; fi
       cmp "${key}decoder.json" "../../records/${key}decoder.json"
       python run_test.py test "$key"
       cmp "${key}native.json" "../../records/${key}native.json"
    )
}
if [ "$#" -eq 0 ]; then set -- wr; fi
for name in "$@"; do run_case "$name"; done
