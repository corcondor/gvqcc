# Packed Cauchy–Lucas composition (research, NOT ADOPTED)

AGENTS.md checked at blob b926d7a0231e29ce153f11360b3f3734a65ec009. Target remains the <=285k shortened decoder. No old complete-decoder fallback. Continuation of the preceding Cauchy–Lucas divisor-block work.

## Physical composition

70 normalized heads, fixed alternating pivot profile, two cosets of the subgroup of order 35 in GF(4096). For a pivot at x_i the normalized action on a selected basis column is (A,B) -> ((X+x_i)A+h_i B,B), with exchanged coordinates for the other pivot. Lucas translation X -> X+x_i permits consumption of h_i into the constant coefficient. The leading coefficient of the monic denominator is implicit. A finite extension of scalar multiplication at zero preserves reversibility but is NOT the exact rational composition in that singular chart. HMR erasure of the old constant word with inverse-product phase repayment was implemented in actual KMB.

- Forward ordinary: 889Q, 3,431,895 ops, 84,570 paid.
- Forward HMR: 889Q, 3,423,960 ops, 81,672 paid, 828 HMR.
- Packed roundtrip with public linear coefficient-phase probe: 889Q, 6,848,758 ops, 163,344 paid, 1,656 HMR. This probe is NOT the DQI phase.
- Independent serialized-gate C++ replay: 7 x 512 random head-fixture executions plus 3 x 7 admissible real-head executions, zero value/workspace/classical/phase-probe errors.

## Adaptive cancellation and liveness

If B(x_i)=0, write B=(X+x_i)B_1, cancel the common factor, and retain h_i; the pair becomes (A+h_i B_1,B_1). The inverse reconstructs the old pair from the retained h_i. Otherwise recover h_i from A_new(x_i)/B(x_i) and divide A_new+h_i B by X+x_i. The rank-adaptive CPU reference includes all weights 0..35, 16 legal cases each, 576 total, zero reconstruction/weight/phase errors and zero head-reversal failures. Only 7/576 cases admit the physical fixed alternating chart without poles. The adaptive layout model observed at most 71 field words including retained canceled heads and unprocessed heads; tags, counters and scratch are not included. Thus width feasibility of the dynamic physical algorithm is NOT established.

## Decision

Not adopted: the 163,344-paid composer by itself exceeds the approximately 10,044-paid matched-panel short-arm budget in PR #678. No full short KMB, no official evaluation, no native KickMix or Lean run; this environment has only Python 3.13 and no Native KickMix or Lean. Do not treat these head-only artifacts as a valid competition decoder. No merge/adoption/submission.

## Archive and hashes

Companion reproducibility ZIP delivered in chat: GVQCC_889Q_packed_Cauchy_Lucas_RESEARCH_NOT_ADOPTED.zip, 22,277,292 bytes, SHA256 4b0df98c8a5c9e63523da0658b8652f8212998f4be8f9b907d44d1169e25947e. Includes complete emitters, independent verifier, adaptive CPU reference, fixtures, receipts and all four KMBs. Original Apache-2.0 notices retained.

Raw packed_0_0.kmb: 6a9805f87d6db36fec79b406aa96ef972ed8fcf8c16a445c64d6f94692eb9adc
Raw packed_0_1.kmb: 848065759b29ce788887fdd2f35256dd22069a073dcf3e1bc540bf5e5f8d11f6
Raw packed_1_1.kmb: e931902788f43536cfd2d5deafe1494a9d1c31e2b97c38af0f70edbe6ea8d829
Raw packed_2_1.kmb: 01616bbd94e7b5590948a644be12a2d0b26259184ec3fec067487d03de6c18ac
