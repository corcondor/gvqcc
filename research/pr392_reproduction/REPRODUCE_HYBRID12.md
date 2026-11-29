# Hybrid12 Compact495M — research only / PR392

Actual adopted parent SHA256: 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.
The new candidate is NOT a submission candidate. The inherited dense and zero errors remain; #384 is not spliced. Native KickMix and official 102400-shot evaluation have not been executed here. The new local Lean laws and CI are at https://github.com/corcondor/gvqcc/pull/392 .

With the pinned raw parent.kmb, run:
```sh
sha256sum parent.kmb
g++ -O3 -std=c++17 obs/splice.cpp -o splice
./splice parent.kmb mux.kmb obs/patch_mux*.txt
g++ -O3 -std=c++17 hybrid12_compact1024_top8_safe.cpp -o hybrid12_compact1024_top8_safe
./hybrid12_compact1024_top8_safe mux.kmb exact8/coeff.txt hybrid1024_top8_safe.kmb 12
sha256sum hybrid1024_top8_safe.kmb
g++ -O3 -std=c++17 -march=native audit_counts.cpp -o audit_counts
mkdir -p new_replay
for p in panel0 batch165_panel panel4 zero_panel; do
 for v in parent hybrid1024_top8_safe; do
  ./audit_counts "$v.kmb" "panels/$p.bin" "new_replay/$p.$v.bin"
  ./audit_counts "$v.kmb" "$p.fresh.bin" "new_replay/$p.fresh.$v.bin"
 done
done
```
`audit_lane_paid.cpp` additionally reports per-lane executed paid counts. The archive includes the original and fresh HMR-seed panel fixtures from the prior source archive, the paired binary output receipts, logs, and rejected alternative compilers. It excludes the adopted parent and large candidate KMB, distributed separately. The input panels were used for validation, not candidate slope synthesis. Static and dynamic gate costs are distinct. The exact-support guard bound is a local bound, not full-tape phase equivalence. Original observer mux sources are reused from the previous archive; see the upstream notice.
