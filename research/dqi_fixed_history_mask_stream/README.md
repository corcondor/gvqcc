# Fixed-history unequal stream + mask liveness (research only)

Score reference is exactly PR447 r3262, 33.343589 (DQI 24e9d894b98af548, Chemistry 3262.0, InvSqrt cd60b936). PR453/454 independently verify the newer 36Q donor c04bf1d0; 33.473495 is a projected combination, not a new official full-package PASS. Do not substitute old DQI. Exact r3262 source ZIP still requires authorized access; no raw-S connector, full decoder score or main/submission change.

This follow-up to PR448 uses the public-mask adaptation principle of PR450 but **not** its incompatible physical-locator parity relations. With 840 pre-normalized packed-factor bits, keep all 50 arbitrary dirty external history bits and c clean external bits, Q=890+c. Each of 17 quadratic charts has its normalized z0=0; 12 of these are borrowed for root reconstruction, leaving 5+c clean scratch during paired-root phase evaluation. Use 2+6 rather than 4+4 low root ANF partition. Hold one nonlinear product of first 2 bits and the first two-variable prefix of next 6 bits. The longest streamed path has length four after prefix caching; hold c-1 additional cross products with persistent controls. For singleton, keep c+11 cross products. Never measure dirty targets. The remaining four clean lines support streamed high-amplitude phase flags. Dirty toggles and high DFS flags are guarded only by ORs of original public ANF coefficients; all guard bits computed once per layout, then cleared. HMR always on clean target, conditional phase repayment with the same guard. Low dictionary dirty echo preserves arbitrary dirt.

Dense count 34*(853-c)+(841-c)+17*(41+3*42)=32682-35*c. Same 50 history wires at every width. This differs from PR455, which frees one DFS line via adaptive affine leaf but its 896Q variant has 46 dirty external history lines; no claim that four may be discarded from the actual raw L/H cut.

## Actual serialized KMB measurements

| Q | clean external | static/dense paid | mixed synthetic mean paid | ops | HMR |
|---:|---:|---:|---:|---:|---:|
| 891 | 1 | 32647 | 24375.2114258 | 4382758 | 16806 |
| 893 | 3 | 32577 | 24351.6796875 | 4368620 | 16876 |
| 895 | 5 | 32507 | 24327.9057617 | 4354482 | 16946 |
| 896 | 6 | 32472 | 24316.0498047 | 4347413 | 16981 |
| 900 | 10 | 32332 | 24268.8916016 | 4319137 | 17121 |

Each candidate: 4096 factor/residue fixtures x 3 HMR streams, all five error counters zero (61440 total). Each includes randomly initialized 50 external dirty lines. Mixed synthetic masks deliberately include zero, all-ones, one-hot and three uniform-random mask modes. Mode means and hashes in receipt; dense cost equals static, no dense paid improvement at 896Q (140 extra). Do not use mixed mean for official score. At 891Q +315 static vs PR448; width benefits conditional on the entire decoder actually fitting 891Q and preserving score. PR428 conditional fresh connector budget shrinks from 11741.626953125 to 11601.626953125 at 896Q or 11426.626953125 at 891Q, before raw-S conversion/gauge/restore. This is not a PR447 cost estimate.

## Reproduce

Use exact owner PR448 companion archive GVQCC_PR448_StreamedDictionary_RESEARCH.zip SHA-256 5e42031a9e93124360c4c44bdf7bc02418b00d29cc1befdb2c751dec65e3bf5f. Extract locally; copy joint_stream.py, joint_residue.py, joint_verify.cpp into repro/. From repro run:
  PYTHONPATH=donor:../donor432 python joint_residue.py 891 893 895 896 900
  g++ -O3 -std=c++20 -march=native joint_verify.cpp -o joint_verify
  for q in 891 893 895 896 900; do ./joint_verify joint_${q}_1.kmb 8 3; done

Original upstream source and NOTICE retained in companion PR448 archive. No raw private fixtures or KMB committed. Lean checks finite 6-variable DFS bound, local guarded echo and HMR identities, width/cost arithmetic. Not proof of full code generation, raw-S factorization or complete oracle. Khattar/Gidney, Quantum 9, 1752 (2025), doi:10.22331/q-2025-05-21-1752; Low/Kliuchnikov/Schaeffer, Quantum 8, 1375 (2024), doi:10.22331/q-2024-06-17-1375. Independent experimental engine only; official kickmix verifier unchanged and required. No merge or submission.
