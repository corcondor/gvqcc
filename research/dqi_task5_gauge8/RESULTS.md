# Task5 Gauge8 + conditional cubic (research only)

Parent Gray128-Reciprocal raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. New complete 900Q raw KMB SHA256 c474b570de24e93cfcf7071f858e0cd8890a01195ab45aff5ae7f8cee0679932; compressed SHA256 f01c223e71c2498bec0d24ed922334d79cb12edec2fc13f19e18d8fae390d31a. Static paid 317994 -> 317976. Ops 437614889 -> 536245294 (+22.538%). Classical bits 795683 -> 845166. No new Q or HMR. Not a submission replacement: dense and zero-syndrome faults remain.

| Actual complete serialized KMB independent C++ replay | n | parent paid | candidate paid | parent/new union | parent/new phase |
|---|---:|---:|---:|---:|---:|
| ordinary |512|161837651|161837002|0/0|0/0|
| batch165 |512|161856322|161855607|0/0|0/0|
| dense |144|45518308|45518110|70/70|38/39|
| zero |144|40458077|40458000|68/68|68/68|
| total |1312|409670358|409668719|138/138|106/107|

Fresh HMR seeds on same inputs: identical paid savings 1639; dense union70, zero union66, ordinary/batch165 zero errors; dense raw phase43->44. Dense original individual comparison: identical syndrome, phase delta only lane42, already restoration-failed; no new union. Scratch and public mask errors zero. Ordinary+batch165 mean 316107.3955078125 -> 316106.0634765625. Conditional score multiplier 1.0000014046228285 if width/repetition/other costs unchanged. Hypothetical +0.00004683 at baseline33.34, not official measured score.

## Mathematics and physical synthesis

Six conditional 8-CCZ blocks over seven live variables. Cubic Boolean ANF, exterior 3-forms, alternating rank/2 elimination of the quadratic slice, exact residual six-variable synthesis, Clifford lower-degree corrections. 256 condition masks x128 assignments x6 =196608 actual local KickMix 1.0.0 comparisons with zero state/phase/classical discrepancies. Max5 paid slots per block; per-pattern nonincrease; original full panels unchanged in actual paid after this step alone.

Add classical-only exact slope search under existing outer scope at gate391392924. Fixed 8 anchors [13,1039,2071,3119,547,1553,2581,3587], independent of test answers. Read the 4024 physical normalized words and current lambda, mu, recompute exact zero count rather than trust dead comparator bits. For each anchor sort all 4023 nonzero-slope candidates (zero slopes excluded in the mode, zero padding), choose most frequent; set lambda = r_a + c_a*mu. Change only if exact support strictly increases. Dual-coordinate products use transpose of finite-field multiplication, not primal matrix. Extracted 4025 coefficients from 472 full Gray sweeps of actual tape, verified actual work coordinates at live seam on 512 lanes. Actual serialized new slice checked against independent finite-field histogram: 1312/1312 exact max over old selection and eight anchors, no support regressions, normalized words preserved and scratch cleared; support gains 115,106,31,15. Distinguish support counts from full measured paid savings 649,715,198,77. The existing phase compiler is unchanged; full-domain correctness on broken decoder trajectories is NOT established.

Six local Lean lemmas and strict axiom workflow. Source committed; CI status must be checked independently. Full candidate, source, local KMBs, verification fixtures/receipts are delivered as conversation artifacts. Complete-circuit new SDK replay and official 102400-shot/private salt not run. No main merge or Kaggle submission. The selector's extra classical instructions are a significant practical drawback. Preserve adopted baseline.
