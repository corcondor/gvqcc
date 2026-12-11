#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./setup.sh
run_case(){
  case "$1" in
    base) key='' ;;
    lazy) key='lazy_' ;;
    wr) key='wr_' ;;
    *) exit 2 ;;
  esac
  (
    cd next/root
    zstd -d -c "${key}full.kmb.zst" > "${key}full.kmb"
    python run_test.py verify "$key"
    python - "$key" <<'PY'
import json,sys
from pathlib import Path
for salt in ('default','notebook-verification'):
    p=Path(sys.argv[1]+salt+'.json')
    assert json.loads(p.read_text())==json.loads((Path('../../records')/p).read_text())
    print('Verified',p)
PY
  )
}
if [ "$#" -eq 0 ]; then set -- wr; fi
for name in "$@"; do run_case "$name"; done
