#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
PARENT=$(realpath "${1:?provide fe62ecc9 raw KMB extracted from GVQCC_score_verified.zip}")
printf '%s  %s\n' fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb "$PARENT" | sha256sum -c -
cd "$HERE"; mkdir -p work
unzip -oq GVQCC_315792_Ledger_Alias_Fusion_RESEARCH.zip -d work/fusion
# Rebuild the exact 315792 baseline before combining the independently obtained #663 patch.
bash work/fusion/rebuild_ledger_alias.sh "$PARENT"
B="$HERE/work/fusion/base_kit/work/stream/chart_seam/reuse_build"
printf '%s  %s\n' a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571 "$B/parent_ledger_alias.kmb" | sha256sum -c -
g++ -I "$HERE" -O3 -std=c++20 portable4.cpp -o work/port4
work/port4 "$B/parent_paid.kmb" template.bin "$B/parent_paid_663.kmb"
(cd work/fusion/base_kit/work/ledger315792; ./splice "$B/parent_paid_663.kmb" splice.tsv "$B/parent_ledger_663.kmb")
g++ -I "$HERE" -O3 -std=c++20 alias663.cpp -o work/alias663
(cd work/fusion/src; "$HERE/work/alias663" "$B/parent_ledger_663.kmb" live.txt alias_safe.txt "$B/parent_663fusion.kmb")
python3 serialize_candidate.py "$B" "$HERE/DQI_900Q_315792_fusion663_RESEARCH_NOT_ADOPTED.kmb.zst"
g++ -I "$HERE" -O3 -std=c++20 paired.cpp -o work/paired
python3 generate_panel.py "$PARENT" work/panel.bin
work/paired "$B" work/panel.bin > work/paired.jsonl
# This is a research circuit, not a valid submission. No automatic upload or official evaluation.
