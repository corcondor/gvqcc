# C45 Bank 5 streaming-basis research — not a submission

Parent: 86c0abc609312096758b111f88ef4341ef098e4c / PR #639. Parent verified 3,202 paid/pass, ANGLE 128Q, whole chemistry 405Q; Bank 5 costs 234 paid.

New frame (4,5,8), 96 mixed products. Nonlinear completion: 17 tested lifts, all 1,219 legal 30-bit delta cells equal; best conditional cost 224. Full generator certificate: free rank 14 + 131 ANDs = rank 145 including seven bridge directions; all 192 mixed control functions available.

Local physical KMB results (independent exact bit-parallel replay, NOT Lean/KickMix/official acceptance):

| Object | paid | width | HMR | instructions | scope |
|---|---:|---:|---:|---:|---|
| Bank5 full research | 231 | 181 | 135 | 52638 | all 1219 legal addresses, 35-bit outputs forward/reverse, clean workspace, zero address/data/workspace/phase errors |
| Streaming prefix | 106 | 128 | 20 | 13091 | cumulative generation rank 108, 8 of 96 mixed products; expected partial data and live checkpoint verified; 78 high scratch lines remain live |

Full KMB SHA256: `57d7b8edb5740f3a3614ef43cce7dc1c40ad6067b131c58dc220941be6875ac4`.
Prefix SHA256: `4e666f8068fb8e8a338dd5eb54bcb7f577e41040ae9d32fe6c9dc2383ff066a3`.
Local research bundle SHA256: `d0b2874f49e26699adca8e62dee6817b471cbdfd0c41ee5b915038a27d33a703` (source and KMBs delivered separately, not stored in this commit).

Streaming cut: with cumulative generated span W and remaining control span T, preserving W intersection (T+F) is sufficient for retaining generated linear directions required by future controls (subject to additional generation and phase constraints). Current run stalls at rank W=108, live rank 92 including F of rank 14, with 88 mixed products pending and no available clean target. Fixed-order audit also exceeds width. These are schedule-specific barriers, not global impossibility results.

Old parent recipe audit: 137 independent generators, 95 output products, two dependent recomputation events (401 and 406). Forty greedy runs, 2500 insertion trials, 444 distinct cached cuts; best tested peak 84, not <=82. No parent reduction established.

Input provenance: angle words recovered from an archived 3211-lineage NPZ; Bank 5 delta matches previous 3202 research certificate at all 1219 addresses. Format template Bank11 matches parent SHA256. Full 3202 coefficient NPZ was not independently recovered for scoring. No official re-evaluation. Lean and native KickMix not run. 181Q full bank violates width cap. 128Q prefix is not a complete loader. If 231 paid can be achieved at 128Q, parent total would be 3199; 3200 requires Bank5 <=232. Current official verified best remains 3202. No Kaggle submission, no main-branch modification.
