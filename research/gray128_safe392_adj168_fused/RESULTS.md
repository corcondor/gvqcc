# Safe392 / Adj168 / fused compare-exchange (research only)

Parent adopted raw SHA256: 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. PR #392 reproduced to raw SHA256 10e625765c1a999b02815e44da4e2143dd1ede6931a3ae6e4a1c312d0954e894. Source generator SHA was independently checked.

The top-8 candidate insert reuses the comparator's XOR difference for the exchange, removing 1,064,960 classical instructions without changing output. Four physical #372 phase-adjoint intervals exchange 168 CCX for 168 CCZ; 150 rank-99 linear factoring intervals remove 18,935 CX. All 154 target intervals (615,464 original instructions) were compared against their original physical gate records before splicing.

Final: 900Q, 495118308 instructions, 311032 CCX, 6818 CCZ, 108 CSWAP, 317958 static paid. Raw SHA256 c777663ce51069178fc860339acee93b14272379b7e9e288121a4ba64679f1f7. Relative to #392: -675549 instructions, -168 CCX, +168 CCZ, paid unchanged. Relative to adopted parent: -36 static paid, +57503419 instructions. The instruction count stays below 499M.

Independent AVX512 C++ whole-tape replay: 1312 fixed distinct inputs with 2 HMR seeds (2624 executions), all raw syndrome and phase outputs match the adopted parent; error counters match as well. Aggregate executed paid -858, CCX -436236, CCZ +435378. Ordinary 512 mean 316089.162109375 -> 316088.8828125. This preserves #392's paid benefit, not a new paid decrease relative to #392; #377's mean 316087.185546875 remains lower but over budget. Known stress value and zero-panel phase errors remain. No new native KickMix/Lean CI/official score, no adoption, submission, or merge.

Three extra GF8 anchors and a final small orbit did not improve cost. Exact orbit plus 30 anchors and a separate final exact orbit variant performed worse than #392. The 640-paid mixed-degree PIT #384 is not physically integrated.

All 333 rank-99 intervals have independent 24-dimensional left/right linear spans (48 combined), no prior nonlinear atom in their input forms and no duplicate products. Conservative scans for exact same-factor merges, direct HMR dead products, scope-preserving commuting duplicates, constant controls and independent quadratic alternating-rank reductions found zero eligible cases. This is not a lower bound for a new rank decomposition.

Reproduction: generate the exact #392 source with its make_hybrid12_compact.py, then run fuse_top.py in this directory or copy it to the source directory. The complete physical patch set and raw KMB are provided as separate research artifacts, not committed. No raw panels, private data or KMB committed here.
