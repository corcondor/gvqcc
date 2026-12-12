#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
root="$PWD"
if [ -e SHA256SUMS ]; then sha256sum -c --quiet SHA256SUMS; fi
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cp -r early36.kmb base adaptive proofs bridgeproof windows ./*.py b534.json "$tmp/"
cd "$tmp"
mkdir receipts
(
    cd adaptive
    python extract_contract.py ../early36.kmb ../base > contract.json
    python paired_emit.py ../early36.kmb pair_test.kmb ../base > pair_test.json
    python transfer.py ../early36.kmb ../base > transfer.json
    python lower.py ../early36.kmb witness.json ../base --verify
    for f in contract.json pair_test.json transfer.json pair_test.kmb; do cmp "$f" "$root/adaptive/$f"; done
)
echo 'PASS adaptive KMB, exit equations, 12 adjacent transfers'
python bridge.py > receipts/bridge.json
python certify.py bridge_pair36.kmb 9313 9561 > receipts/pair.json
python certify.py bridge_chain36.kmb 9313 10811 > receipts/chain.json
python bridgeproof/bridge_cert.py . > bridgeproof/verified.txt
cmp bridgeproof/verified.txt "$root/bridgeproof/verified.txt"
echo 'PASS second carry representation, 11 joint boundaries'
python reference37.py > receipts/reference37.json
python budgets.py > receipts/budgets.json
python borrow36.py > receipts/open36.json
for f in *.kmb windows/*.ops; do cmp "$f" "$root/$f"; done
echo 'PASS wider controls and expected differences of incomplete windows'
python d14_obstruction.py early36.kmb > receipts/d14.json
(
    cd proofs
    python check.py > ../receipts/parity.json
    args=()
    if command -v g++ >/dev/null && [ "${NO_CPP:-0}" = 0 ]; then
        g++ -std=c++17 -O3 -fPIC -shared fast.cpp -o fast.so
        args=(--fast)
    fi
    python difference.py "${args[@]}" > ../receipts/difference.json
    python difference.py --product "${args[@]}" > ../receipts/first_product.json
    python suffix_bound.py "${args[@]}" > ../receipts/suffix_bound.json
)
if [ "${FULL:-0}" = 1 ]; then python cubic.py early36.kmb base > receipts/cubic.json; fi
for f in receipts/*.json; do cmp "$f" "$root/$f"; done
echo 'PASS exact replay and recorded certificates'
