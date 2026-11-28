# Research only: safe exact orbit + sparse GF(4096) chart

Reproduced #372 raw KMB byte-for-byte:
94100ccccca318981247bfc87a45da24d37012ffe047ddb78d649f4a66cc2b43.
Adopted parent SHA256: 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.
New complete KMB SHA256: a453b2d223f0c08031d4ba67a935c8dd0d683e0efb1ee08a9005049ea7054816.
900Q, 317988 static paid, 597222389 ops, 846959 classical bits.

Transfer #360 exact incidence orbit + eight fixed design-seeded anchor searches to #372 after its four adjoints/six phase mux patches. Every new candidate has >=2 additional exact regular zeros among 4025 rows, rejecting slope zero. This guarantees >=11 paid improvement of the *local* 11-weight guard family even if its one exceptional predicate activates, assuming the #357 guard model. It is NOT a proof of whole-tape phase equality for unrestricted gauge moves on faulty states.

Replace #372's dense ghost frame by descending recurrence shear over GF(4096), modulus 0x1053:
S[j] += 1301*S[j-1]+2602*S[j-2] for j=69,...,2. Reverse in ascending order.
First two words remain exact, residual words vanish on the 24-dimensional quadratic recurrence space. 8228 CX each direction vs 9951. Keep 32-bit Toeplitz projection and real fresh HMR seed; collision probability <=2^-32 for each fixed nonzero point under independent fresh seed. The transform is bijective, not a repair for upstream lost information.

Independent tests: 840 basis inverses, 24 pure ghost basis cases, 2048 random inverses, 16096 finite guard arithmetic comparisons, 808 leading-pivot positions. Whole adopted tape cross-CCX/CCZ search: 311200 CCX, 6686 CCZ, 508972 forward and 490438 reverse transport steps, no admitted match. No new nonlinear cancellation claimed.

Matched independent C++ replays (#372 -> new):
- ordinary512: 161845571 -> 161845186, zero errors
- batch165/512: 161863942 -> 161863601, zero errors
- dense144: 45520468 -> 45520369, 68 restoration/union errors and 36 raw phase errors in both; dirty and mask errors zero
- zero144: 40460117 -> 40460084, zero errors
Total 858 executed paid reduction. This does not establish per-lane dominance. 
Actual complete KickMix 1.0.0 using scope-neutral split, shared simulator: 32 shots (16 zero, 8 ordinary, 8 captured) all clean, paid 10118584 -> 10118573.
Official-source sampler/SeedSequence/Simulator/error functions with explicit fixed seed 20261129, 8 x 256 = 2048 shots, scope-neutral chunks:
- #372: value0 phase0, dirty0 mask0, paid 647378882, mean 316102.9697265625, cost on this 2048 panel 1922305316654.4065.
- new: value0 phase0, dirty0 mask0, paid 647377760, mean 316102.421875, cost on this 2048 panel 1922301985024.9307.
Actual paid saved 1122, cost on this panel down 3331629.475830078. Clopper-Pearson effective error 0.04239671930142635, repetition factor 7.507732187290039. Standard 102400-shot official verification not performed; no Kaggle score or aggregate-score claim.

No cost dominance over adopted: ordinary512 mean +14.716796875, static -6, dense errors remain. Do not submit or merge. Instructions increased by 113702074 vs #372; main and adopted candidate unchanged. Lean local laws only; CI independent of empirical full-tape receipts. Full KMB and reproducibility source archive supplied in conversation.
