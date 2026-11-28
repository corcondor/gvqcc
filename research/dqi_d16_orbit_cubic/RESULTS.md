# D16 fixed-orbit and conditional cubic fusion (research only)

Actual complete KMB: adopted parent SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. Intermediate D16 six-block exact cubic rewrite 91c6023cbf2e4dcc4c3db12fd47b9732245fa21d5f786fe276d39828d2b41b72, 196608 local Boolean comparisons, 317982 static paid. Integrate #360 fixed-degree-71 invariant orbit only, not unrestricted anchors. Exact 4025 coefficients from physical tape. Invariant nu=lambda+M_2131^T mu; orbit search compares exact slope multiplicities. New private classical bits disjoint from D16 scratch. No verification samples used for synthesis.

New raw SHA256 cf1deaa62cf9b61fab68e69afe3feff59e0642eb3a60ecce01735b3575500522; compressed bc2cdef47b6ea4c0678269cfe2f5facb15fd53ac9239c0e23095a18f3b1cee25. 900Q, 845307 classical bits, 450693167 operations, 317994->317982 static paid. C++ full-tape paired replay, twice with same four panels and seeds (second includes per-lane costs):

|panel|shots|parent paid|new paid|paired phase/value/mask differences|per-lane saving|
|---|---:|---:|---:|---|---|
|zero|144|40458077|40458077|0/0/0|144 x 0|
|dense|144|45518308|45518308|0/0/0|144 x 0|
|ordinary|512|161837651|161837640|0/0/0|511 x 0, 1 x 11|
|batch165|512|161856322|161856311|0/0/0|511 x 0, 1 x 11|

Ordinary mean 316089.162109375 -> 316089.140625. No additional measurement; inherited dense union70 and zero phase68 remain. +13078278 instructions. No claim against #360 unrestricted variant, no official 102400-shot/score or SDK verification, no main merge/submission.

## Joint observer analysis, not a paid saving

Three #355 physical sites (zero-based inclusive product intervals, last difference erased):
- 436921023–436921674, 436932561; 2002 CZ, 12 HMR.
- 436932653–436933214, 436941895; 1973 CZ, 12 HMR.
- 436942032–436942622, 436951605; 2078 CZ, 12 HMR.
All 6053 affected CZ before first HMR. Exact affine transport of controls, conditional CX pairs cancel at HMR boundaries. Each control rank24, each pair rank48, total rank48. All 126 quadratic vectors independent. In 1296 active lanes, each observed spectator rank12, total rank36, zero intersection with controls, no single-term zero/low-degree collapse. These observer rank statements are sampled, not universal. Fourth site not located.

Separate small model: convolution of linear polynomials over quadratic extension of GF4. Six-dimensional output-matrix space. 7225 projective rank-one matrices, 6885 nonzero quotient points. All 23698170 pairs of distinct quotient points examined; 173570 have >=8 representatives; max span rank6 among those. Rank <=8 would require quotient dim<=2, hence no rank8 decomposition in this small model. Rank9 by 3 quadratic-extension multiplications. Not a full 126-product lower bound; physical field frame identification remains open.

Reproduction archive supplied in conversation: GVQCC_D16_Orbit_Cubic_Fusion_Sources_Receipts.zip SHA256 5bfdd39abc46f8ff4153ed9cde988c0957cee9f13943785759023ac12031ecc4. Includes full emitters, observer extraction, per-lane audit, GF4/GF2 search, input fixtures, exact hashes and Lean source. Reconstruct intermediate using supplied d16_adaptive_emit.cpp. Then adapt #360 orbit_patch.cpp header admission to (900,796104,437703087,317982), run extract_c on original, orbit_patch intermediate coeff.txt fusion.kmb 0. Local Lean/KickMix binaries unavailable; local identities registered, not claimed checked. No complete formal equivalence.
