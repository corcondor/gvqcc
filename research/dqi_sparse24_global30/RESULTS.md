# Sparse24 global-reserve exact30 / sampled22 integration

Research only. Base commit e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43, experimental Sparse24 raw SHA256 d95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6. Original Gray128-Reciprocal parent raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. Rebuild from the exact parent using #372/#381 physical observer+exclusive mux plans, fixed 8 design anchors and 22 distinct GF8/GF16 anchors from #378 (no duplicates in this union), #376/#381 sparse recurrence and e8bd03b 24-bit guard, then #382 scope-aware private-shadow DCE. No measurement postselection or validation-dependent anchor design.

Count the incumbent's actual 4025-row support, rather than trusting the stored best score. Set threshold orig+1. Upon admission replace threshold with the exact candidate support, rather than adding 1 again. Hence final support either stays at orig or is >=orig+2, and maximizing subsequent candidates needs only strict improvement. The reserve covers the one additional 11-paid guard under #357's local model, not whole-oracle phase equivalence. All 30 anchors and fixed-nu orbit are searched exactly in the strict version. Alternative: first eight exact, next 22 propose up to four slopes from 512 fixed sampled partners each, confirm every candidate against the full 4025 rows. No approximate admission. The original 24-bit conditional collision bound is unchanged, not a whole-circuit error bound.

Physical full 900Q strict KMB before DCE: 868536141 ops, 317980 static paid, raw 04b659c5f9a252493903054954e38d4b38ea6c4ae1682c64bb26d9d123460fee.
After DCE: 868033295 ops, 317980 paid, 846959 classical bits, raw 9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9; zstd 3d66ef41042b1527d7428dc9fe30d206beac410099a1a668f8ab91af701e1c74. Removed 502846 private writes. Independent C++ complete replay of the DCE and pre-DCE tapes byte-identical for recorded final syndrome/phase/paid on all 1312 cases. All HMR retained.
Sampled version: 656578741 ops, 317980 paid, 853223 classical bits, raw 7fa2966a0c0fefd5497e5ea410c3d2e7164f7004eb3c260ae0d0e6b73457f11f.

| panel | n | e8bd03b archived paid | strict | sampled |
|---|---:|---:|---:|---:|
| ordinary |512|161843074|161842414|161843008|
| batch165 |512|161861569|161861217|161861492|
| dense |144|45519793|45519639|45519738|
| zero |144|40459540|40459507|40459540|
|total|1312|409683976|409682777|409683778|

New actual complete replays save 1199/198 paid versus archived matched-panel baseline receipts, not a new direct replay of e8bd03b. All 1168 non-dense shots clean. Dense strict 68 value / 35 raw phase / 0 dirty / 0 mask / 68 union; sample 68/36/0/0/68. Original dense baseline phase36. Aggregate counts, not per-lane dominance. No new proof of general restoration.

Actual KickMix 1.0.0, scope-safe chunks on same simulator, official-source input generation/error/cost functions, same explicit seed 20261129, 8x256 shots:
| circuit | total paid | mean paid | value/phase/dirty/mask | cost on this panel |
|---|---:|---:|---|---:|
|e8bd03b (prior receipt)|647369760|316098.515625|0/0/0/0|1922278230091.057|
|strict|647368066|316097.6884765625|0/0/0/0|1922273199983.809|
|sampled|647369562|316098.4189453125|0/0/0/0|1922277642156.4434|

Strict saves 1694 paid; sample 198; strict local DQI formula cost down 5030107.248 (same sample size and error overhead). Not the unmodified standard 102400-shot run or aggregate official score. SDK verification elapsed strict 80.08s, sampled 62.33s in this environment. Strict normal mean on matched ordinary512 =316098.46484375, still +9.302734375 against adopted parent 316089.162109375. Instructions increase by 270823498 vs Sparse24, sampled increases by 59368944. Not submission-ready.

#383 refutes q548 global-zero equivalence; q412 sample evidence and late measurement dependency not a valid repair. #373/#384 residual PIT kernels lack live physical seam, #368 local width loan lacks certified whole-tape application, #351 reciprocal caching is fixed-profile only. #362/#366/#372 overlap, so do not add savings a second time. #369/#371/#380 cubic/quartic alternatives are not independent paid reductions compatible with this exact24 guard. Dense information-loss remains unsolved. Other benchmark circuits unchanged, no main merge or Kaggle submission.

Companion archive GVQCC_Gray128_Sparse24_Global30_Sources_Receipts.zip SHA256 f044f2eca45946fc3ee18bf5c9d8c4f8341699100c04ddd33c8ee3dd8abc4ca7 includes actual compilers, physical patches, verification scripts, matched fixtures and new raw receipts. Lean local reserve/liveness identities are not a proof of the full tape.
