# QV2 889Q: commuting quadratic tensor rank contraction

Research-only continuation of #556. No submission or merge.
Parent SHA256: 56098debbd019238f933c75b7c475a962fbcc77cd39428510a2f0f2e2ae896ef
Candidate SHA256: 10f3195be9beb01d9f6a56ed3317f3fd877c454c7de225af94d617fdb186e81e

Exact common-control contraction: transport the controls covariantly and directions contravariantly through affine gates, ensuring every transported control annihilates every update direction. Factor the common-control coefficient matrix over GF(2). Restore any lower-order terms separately. No additional quantum wires. Preserve HMR sequence.

| metric | #556 | deterministic candidate |
|---|---:|---:|
| qubits | 889 | 889 |
| operations | 58413215 | 58413579 |
| CCX | 324829 | 324805 |
| CCZ | 8003 | 8003 |
| CSWAP | 840 | 840 |
| HMR | 65290 | 65290 |
| static paid | 333672 | 333648 |

Two accepted half-open intervals in parent: [15372609,15372763), [45071725,45071812). Each has 13 independent input covectors, 24 independent output directions and a rank-12 common-control matrix; 24 CCX become 12 CCX. All 8192 assignments to the abstract inputs independently checked per block. Coefficient equality also checked in the compiler. Lean checks extracted column equalities and local distributivity, not physical parsing or total decoder correctness.

Whole-tape scan: 4552 blocks, 4113 eligible, 439 skipped due to basis cap, 3885 cache hits, 228 unique tensors. Deterministic result saves 24; no random flips needed. A randomized variant gave the same saving and 426 more instructions.

Native KickMix 1.0.0 matched diagnostic, 4096 shots: 333227.29052734375 -> 333203.29052734375. All raw output comparisons including phase/mask agree; 2048 ordinary-distribution shots clean on both. 420 inherited value errors in the 1024 uniform-all-weight panel on each; dense 1024 clean. Phase count on value-correct shots zero, mask errors zero. This is NOT an official score or universal correctness proof. HMR unchanged. QV2 remains above the competitive zero-error break-even, and inherited errors remain. Do not adopt or submit based on this diagnostic.

Full source, physical-basis certificates, native test log and compressed full KMB are provided in the separate research archive.
