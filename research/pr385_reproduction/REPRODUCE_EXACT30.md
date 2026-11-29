# Exact #385 recovery; not a new scoring candidate

Exact baseline #385 post-shadow-DCE raw SHA-256 `9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9` (900Q, 317980 paid, 868033295 instructions) was recovered byte-for-byte. Before DCE SHA-256 `04b659c5f9a252493903054954e38d4b38ea6c4ae1682c64bb26d9d123460fee`, 868536141 instructions. Reproduction uses PR381 archive and adopted raw KMB, not new random input.

1. From extracted PR381 source archive, follow REPRODUCE.md through `orbit8.kmb`, and regenerate `joint24.kmb` with the 24-bit generator from this bundle (`hybrid_sparse24.cpp`). Check raw SHA-256 `d95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6`.
2. Put this bundle's C++ sources and native.hpp beside that file and coeff.txt. Run:
```
g++ -O3 -std=c++17 final_reserve.cpp -o final_reserve
./final_reserve joint24.kmb joint24_reserve.kmb
g++ -O3 -std=c++17 reconstruct30_row.cpp -o reconstruct30
./reconstruct30 joint24_reserve.kmb coeff.txt exact30_pre.kmb 22
sha256sum exact30_pre.kmb
g++ -O3 -std=c++17 shadow_dce_fast.cpp -o shadow_dce
./shadow_dce exact30_pre.kmb exact30.kmb
sha256sum exact30.kmb
```
The actual additional anchors are sorted by **physical row index**, not by field element. Two other orders generated the same dimensions/count but different byte hashes and were rejected.

Independent complete C++ replay on the existing ordinary512 panel (same fixture as #385):
```
g++ -O3 -march=native -std=c++17 audit_ccx.cpp -o audit_ccx
./audit_ccx exact30.kmb pr372/toe/panels/panel0.bin ordinary_exact30.bin
```
Result: errors 0/0/0/0/0, 161842414 paid, 158320921 CCX, 3466197 CCZ, exactly matches #385's archived ordinary512 paid. This is not a new KickMix run; SDK unavailable in current environment. #385 previously recorded 2048 official-source mean 316097.6884765625. No score or paid improvement claimed.

The versioned classical-guard/ANF product search is experimental, with timed-out full scans and no accepted edits observed before timeout. Do not treat it as a proven compiler or a replacement. No new Lean result or full-circuit optimization.
