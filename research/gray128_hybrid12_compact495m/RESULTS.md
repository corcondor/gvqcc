# Hybrid12 compact 495M (research only)

Parent raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0 verified from the actual KMB. Reused six physical mux patches (not four phase-adjoint patches), 437615779 ops / 317958 static paid. Insert a classical-only candidate search at original operation 391392924. Eight design-seeded anchors + four GF16 anchors and one invariant anchor; 1024 sampled slopes, top eight candidate modes, exact full 4025-row Gray support count with carry-save reduction. Nonzero slope required, strict >=2 gain for regular anchors, >=1 for invariant anchor. This is NOT exhaustive Exact12 or a universal phase-equivalence proof. No fixture-derived parameters.

Actual complete 900Q KMB raw SHA256 10e625765c1a999b02815e44da4e2143dd1ede6931a3ae6e4a1c312d0954e894, 495793857 ops, 317958 static paid. Prior #377 Hybrid12: 597657634 ops. New candidate is 101863777 fewer ops and 3206143 below the 499M cap. Parent 437614889 ops; NOT instruction-nonincreasing relative to adopted parent.

Independent AVX512 C++ full tape replay, same 1312 inputs x 2 HMR seeds:
- ordinary512 parent 161837651 -> 161837508; second seed 161845878 -> 161845735, no errors.
- batch165/512 161856322 -> 161856124; second 161866291 -> 161866093, no errors.
- dense144 45518308 -> 45518242; second 45507420 -> 45507354. 68 value/70 union errors unchanged; phase 38/43 unchanged.
- zero144 40458077 -> 40458055; second 40447969 -> 40447947. Phase 68/66 unchanged.
All paired syndrome/phase bytes identical; dirty/public-mask error counts 0. 858 total paid saved across 2624 executions (1312 distinct inputs). Per-lane paid on original seeds: improved 10+11+3+2 = 26, worsened 0, unchanged 1286. Ordinary mean 316089.162109375 -> 316088.8828125. Prior #377 full exact search 316087.185546875 on this panel; the new compact search does not retain all its savings.

Rejected gain1 compact candidate: 480207645 ops, -704 total paid/1312 but one extra dense phase error. Alternative mixed exact4+sample9: 495315108 ops, -341 total paid/1312, matching phase/syndrome. The top8 reserve candidate is preferred on these comparisons, not an official score/adoption claim.

Reproduction from the previously delivered Compact18 source/receipts archive:
  g++ -O3 -std=c++17 obs/splice.cpp -o splice
  ./splice parent.kmb mux.kmb obs/patch_mux*.txt
  python3 make_hybrid12_compact.py
  g++ -O3 -std=c++17 hybrid12_compact1024_top8_safe.cpp -o hybrid12_compact1024_top8_safe
  ./hybrid12_compact1024_top8_safe mux.kmb exact8/coeff.txt candidate.kmb 12
Use audit_counts.cpp from the same archive for all four original and four fresh panels. Input archives and full KMB intentionally not committed to the public repository.

#384 640-paid PIT is still unspliced: its 816-line AB+CD phase-only ABI is not established at a removable full-tape interval. No dense or zero repair; no new native KickMix (SDK unavailable locally), no 102400-shot score, no submission, no main merge. Lean proves local arithmetic identities only; CI result separate.
