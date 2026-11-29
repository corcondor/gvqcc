# Byte-exact recovery of #385 and Exact38 full KMB

Research only. Do not merge or submit. Recovered adopted Gray128 raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0 and PR381 sources from file library. The regenerated e8bd03b Sparse24 raw KMB SHA256 d95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6 matches exactly. Reconstructed #385's ascending-row GF8/GF16 anchor ordering, once-only reserve and original eight anchors. Both #385 raw hashes match byte for byte: pre-DCE 04b659c5f9a252493903054954e38d4b38ea6c4ae1682c64bb26d9d123460fee, post-DCE 9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9. The exact pre-DCE parent was independently re-executed, not inferred from archived receipts.

## Physical modification

Append eight additional deterministic design-seeded nonduplicate anchor searches (row indices 2251,2103,2987,2497,3791,381,1905,3618), then one fixed-nu orbit search. Insert at the physically verified selector cleanup seam before private classical scratch is cleared. Retain the original exact support admission and threshold, quantum columns, HMR ordering, scopes and original 24-bit phase guard. Apply #382/#385 exact private-bank DCE again (502846 private writes removed). No new quantum gates or width. Quantum state and phase equality checked on each replay; no claim of general phase invariance for unrestricted anchor changes. The final candidate is 900Q, 317980 static paid, 979513005 ops, 846959 classical bits. +111479710 instructions vs #385 post-DCE.

Raw candidate SHA256 a2ae269d0b350586d2ea39f8a98447eafaa32850967aae6c18f333f674386a92.
Zstd SHA256 5492b8b0ac71dcd4d969ecb4f2ccff076cb2691eda9e46f07c6897f17380a30a.
Pre-DCE candidate SHA256 7b5af6092e86ca515c7bfe932dedf56e4c8f6d7a949d71eafa8b362a18451671.

## Actual full-circuit C++ paired replay

| panel | shots | exact recovered #385 pre-DCE | final Exact38 DCE | saved | parent/new union errors |
|---|---:|---:|---:|---:|---:|
| ordinary |512|161842414|161842304|110|0/0|
| batch165 |512|161861217|161861096|121|0/0|
| dense |144|45519639|45519595|44|68/68|
| zero |144|40459507|40459155|352|0/0|
| total |1312|409682777|409682150|627|68/68|
| official-source sampler, independent C++ HMR RNG |512|161854181|161853983|198|0/0|

Exact final candidate and byte-exact pre-DCE parent read back and independently simulated. All 1824 paired outputs have byte-identical restored syndrome and phase. Dirty and public mask errors zero. Dense restoration68/raw phase35 unchanged. The source sampler uses the actual verifier's sample_shots and optimal_dqi_weights with standalone GF4096 tables; HMR RNG is not native SDK. Mean ordinary 316098.46484375 -> 316098.25; fresh 316121.447265625 -> 316121.060546875. The fixed-nu-only extension yielded zero savings; 12-extra-anchor experiment saved 803 on matched 1312 but increased dense raw phase35->36, rejected. Exact product witness full scan on joint24 yielded zero replacements. No q548 shortcut, no reduction in hash width. No direct native KickMix new run (package installation failed due DNS). No 102400-shot standard verifier, official score increase, or adopted Gray128 dominance established. Do not count the 627 and 198 as single-shot savings.

## Reproduce

Full actual source, raw outputs and original PR381 source archive: GVQCC_Exact38_Sources_Receipts.zip, SHA256 fde90b510bad716c1856bef38633e217416863522047331e9b8ad69292e31cfe (separately delivered artifact). REPRODUCE_Exact38.md includes complete commands and pinned hashes. Compile original splice/orbit_joint/hybrid_sparse24 to recover e8bd03b; compile exact30_roworder.cpp; apply shadow_dce.cpp to verify #385 final hash; extend_exact30.cpp with argument 8; apply shadow_dce.cpp and verify final raw hash. AVX512 independent audit_matched.cpp, fresh_official_panel.py, compare_final.py and all replay output receipts included. The exact source archive is required; this repository report alone is not a complete build kit. No merge/submission/main change.

## Local mathematics

Once an incumbent has been admitted with the global reserve, strict support improvement by at least one covers a possible one-unit worsening of the single exceptional 11-paid guard. This is only a local guard-cost statement. It does not prove full circuit phase equivalence or monotone official cost. The actual four matched panels and independent fresh sampler are the evidence for this physical candidate.
