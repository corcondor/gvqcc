# D10/D11 mixed-degree PIT and sampled exact-support orbit (research only)

## Full physical circuit experiment

Base: #377 cubic Ghost36 repaired KMB, raw SHA256 bbbde26cd60cd1a5637e8015d15e312704a77908bda0480aab61a33cdc09e7e7, 900Q, 317992 static paid, 643109815 instructions. #378/#381 binaries not accessible here. Do not imply a physical splice onto either. Retain Ghost36 repair and old exact 12-anchor selector; defer intercept recovery; add 18 anchors sampled from GF8/GF16 union with 512 fixed design partners each, exact 4025-row admission, then final fixed-nu orbit. No quantum or HMR instruction in replaced interval [391395507,551436369); all quantum operand columns and surrounding tape retained. Candidate raw SHA256 a15f82f7af292dd5c32b6f8b5a9198365fc4d5f4d538a1d5145ccd75208a387f; 900Q, 317992 paid, 676733960 instructions, +33624145 ops. Compressed SHA256 45a34c0038f7a17a8cd2bc078bab3cedbecd69356b6eed39ee3aae333c749d7d. C++ independent full-tape replay:

| panel | lanes | old paid | new paid | saved | union errors old/new |
|---|---:|---:|---:|---:|---:|
| ordinary |512|161845615|161845527|88|0/0|
| batch165 |512|161864056|161864001|55|0/0|
| zero |144|40460290|40460290|0|0/0|
| dense |144|45520470|45520459|11|68/68|

1312 matched, 154 saved, 14 improved, 1298 unchanged, 0 worse; all syndrome/phase results identical. Ordinary mean 316104.716796875 -> 316104.544921875; worse than #378's reported 316103.2773; not a competitive replacement. Exact support admission is not a universal proof of full-circuit paid monotonicity (special guard can change).

## Negative admission for q548
Adopted original KMB 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. q548 active after op420682099 until HMR422116711. Ordinary512 and batch165512 no zero input or active flag, dense144 four zero inputs and four flags; zero144 only 128 flags, 16 false negatives all outer scope inactive. All 68 original final phase errors in zero144 have active flag; prefix phase errors 62 and subsequent phase difference 70. Prefix-only correction leaves 70 errors. No replacement. Subsequent #383 independently finds 33 false positives in 1815 structured legal shots; q548 is a local 12-bit zero flag, not global zero. #382's shadow liveness and #383's sparse28 diagnostic are useful but separate; #383 weakens conditional bound to 2^-28 and does not beat adopted normal cost. Do not add independent deltas.

## Mixed-degree residual identity test
Four degree <=16 polynomials over GF(q), q=4096, R=AB+CD. For fixed nonzero R, x counts roots in GF(q^2) outside GF(q), l counts GF(q) roots. x even by Frobenius pairing; x+l<=32 implies xl<=256. Two independently sampled nonbase GF(q^2) points (uniform low limb, high limb from two draws, first nonzero else 1, max point mass <=(1+2/q)/q^2) and two independent uniform GF(q) points. Probability all evals vanish <= (1+2/q)^2 (xl)^2/q^6 <= (1+2/q)^2 2^-56. Independent random Toeplitz55x72 contributes <=2^-55 for nonzero evaluation vector. Union bound 4.164691925932189e-17, vs #373 6.24602144944e-17. Fixed R and fresh independent coins required; not global DQI error rate. No full-tape splice.

Actual 900Q local serialized KMB, 816 data bits +55 projection +29 scratch, 639 CCX+1 CCZ, 640 paid, diagnostic ops788059, HMR916, SHA256 a35666265ba62a5f124dd339cba1a5780301e393fbd174b9d9bbe58661fcba6f. Clean artifact ops788257 SHA256 c91dbb591a09951e79e34ab73ec1c376cb927c7e0cc2121c6c66c9d783c05f83. 512 independent gate replay shots (128 fixtures incl cancellations and 32 distinct base roots x4 seeds): restore/phase match, zero observed collisions. Rank42/#360 and rank99/#373 tensors reused, basis checks 144+576. 564 products +76 AND/phase paid, down 28 vs #373 local only. No new tensor rank claim. Exact archived Python generator and native CI included; strict Lean verifies eight local arithmetic/Boolean statements, not all field/probability or full circuit semantics. #377 local native CI repaired section11 mandatory 8-byte zero trailer at 99adc18, successful 46201651804. Whole-circuit new KickMix official 102400-shot and Kaggle score not established. Full KMB, selector/audit sources and fixture receipts distributed separately. No main merge, submission or adoption.
