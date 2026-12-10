#!/usr/bin/env bash
set -euo pipefail
# Install ziglang 0.15.2, numpy and kickmix 1.0.0 in a dedicated Python environment.
base=https://raw.githubusercontent.com/corcondor/gvqcc/e18fe95cabd6abe0f3ba833cc9b9391711f4b248/research/dqi889-class-moments-20261210
mkdir -p source/support/bits crt-witt-phase
for f in source/divisor_fraction.cpp source/rank34_tail.cpp crt-witt-phase/residue_hmr.cpp source/support/gates.hpp source/support/integer_labels.hpp source/support/inverse12.hpp source/support/projected_syndrome_basis.hpp source/support/rank42.hpp source/support/small_ranks.hpp source/support/tower.hpp source/support/truncated_series.hpp source/support/kmb_writer.hpp source/support/bits/stdc++.h source/LICENSE source/NOTICE; do curl -fLsS "$base/$f" -o "$f"; done
cp normraw.cpp crt-witt-phase/
python - <<'PY'
p='crt-witt-phase/residue_hmr.cpp'
s=open(p).read()
s=s.replace('vector<char> buffer;', 'vector<char> buffer; array<ofstream,10> streams;')
s=s.replace('buffer.reserve(1 << 20); }','buffer.reserve(1 << 20); if (which==-1) for(int i=1;i<=9;i++) streams[i].open("plane"+to_string(i)+".bin",ios::binary); }')
s=s.replace('if (!which) lengths[plane] += sizeof(T);','if (which<=0) lengths[plane] += sizeof(T);\n        if(which==-1) { streams[plane].write(reinterpret_cast<const char*>(&entry),sizeof(T)); return; }')
open(p,'w').write(s)
PY
python -m ziglang c++ -O3 -std=c++20 -I source/support crt-witt-phase/normraw.cpp -o normraw
./normraw -1 0 63 > geometry.txt
python make_kmb.py > build.json
python -u test_native.py | tee native.jsonl
./normraw 0 0 0 > fraction_only_geometry.txt
