#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 compile.py --quotient
mv fixtures.bin fixtures_quot.bin
printf '%s  %s\n' ecca26c5b45a5cf1ce61dd1d4d9fad79cde540c9233f20d838d13b90d3824d8e program.bin 7b97ad5851499b713bfe4c15660bb58da11076ac001471638e3e86629545328d fixtures_quot.bin | sha256sum -c -
python3 whole_debt.py
g++ -O3 -std=c++17 expand_new.cpp -o expand_new
./expand_new new_program.bin new_full_884.kmb
printf '%s  %s\n' bb9ad883dcaf8be5ec13b92d0f13c315d83aa88ac821651d9f013b8d0a050709 new_full_884.kmb 4fe7315974d5de3f4a2f5209d4631dd995e66c0ddbdddcbb4d90f79ecc314880 new_fixtures.bin | sha256sum -c -
zip -9 new_full_884.kmb.zip new_full_884.kmb
