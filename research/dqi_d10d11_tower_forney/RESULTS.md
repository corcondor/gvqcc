# D10/D11: root-gated norm tower and direct public-mask phase
Research only; base PR #343. This is a serialized **local leaf**, not the raw syndrome DQI circuit. No main merge or submission.

Contract: original 12-bit locator evaluation P, nonzero denominator D on a valid root, numerator N, classical 12-bit mask M, clean scratch. Restores inputs, mask and scratch, applying (-1)^( [P=0] * parity(M & (N / D)) ); inverse(0)=0 is the totalization for off-domain tests.

| Stage | Paid |
|---|---:|
| root conjunction | 11 |
| GF4096/GF64 norm | 15 |
| GF64/GF8 norm | 6 |
| gate three GF8 norm bits by root | 3 |
| quadratic GF8 inverse ANF | 3 |
| GF64 inverse reconstruction | 12 |
| output-free GF64 products, contracted to phase | 30 |
| Total | 80 |

71Q = 36 quantum input bits + 35 clean scratch; 80 classical bits incl. 12 public-mask bits. 50 CCX, 30 CCZ, 68 HMR, 6394 instructions. GF8 rank6, GF64 rank15 certified by basis pair evaluations. Root gate is moved to the bottom norm, so the reconstructed inverse is zero off-root. All bilinear intermediate products erased with HMR and exact conditional CZ debt. Final contraction does not materialize 12-bit inverse.

Independent Python bit-packed gate interpreter: 4096 root denominator words, 4095 nonroot locator words, 49152 root one-hot mask cases; two HMR seeds, 114686 total state/phase/scratch/mask checks, all pass. Zero denominator included. Local KMB SHA256 0319adf4c2da18437466c649749fbf5fd5caf3a1af16345fa2528182cf32ad37. CI re-emits and verifies hash, with six local Lean obligations. SDK/KickMix not available in this execution environment, and not claimed. Lean obligations are local and not a complete compiled circuit proof.

PR #343 reports 95 paid per point in a diagnostic complete decoder. 95 vs 80 is a local reference only, not a matched whole-tape comparison; 15*4095=61425 is conditional arithmetic, not a verified complete-circuit reduction. Gray128 #314 KMB SHA256 994ac1f372211f3599912ab7aeba8063e5332190c904769de853c58bdb600fff; its CI artifacts available in this session contain only logs, not that KMB. No verified splice, no measured complete DQI paid reduction, no official score. Need align root leaf ABI, locate actual target windows, certify 35 clean scratch bits or reallocate, and run paired full native KickMix with ordinary/known stress/low-weight/dense/private-salt panels. D10/D11 only; no overlap edits to D12-D16.
