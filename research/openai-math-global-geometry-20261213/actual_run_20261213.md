# Actual full-size InvSqrt36 optimization — 2026-12-13 JST

Status: executed on real competitive circuit and equivalent inlined circuit; no improved candidate. No adoption/submission. Original circuit builder: Syed Asad Ali. Prior parent PASS receipt is not a new official verification.

## Inputs and measured results
| | parent | inlined2 |
|---|---:|---:|
| KMB SHA256 | b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183 | d41766b808f4c603dfd244c749cd46b735943d4c891ac37e5a6be429146a55ea |
| Instructions | 20616 | 20695 |
| Q | 36 | 36 |
| Arbitrary rotations | 33 | 33 |
| Expected paid | 1421.9375 | 1421.9375 |
| Expected T | 5.5 | 5.5 |
| Live CCZ considered | 78 | 116 |
| Guarded phase terms / groups | 560 / 560 | 826 / 826 |
| Optimizer status | Optimal | Optimal |
| Selected expansions | 0 | 0 |
| Cost delta | 0 | 0 |

Exact bitset ANF replay on all 3,133,452 legal x values with 1,221 formal HMR variables on each full tape; all input and ancilla bits restored exactly. This does not independently prove every original phase. No new Native KickMix verifier run. Previous official default receipt of actual parent: 59,729.51768311712, PASS, 200,540,928 shots; unchanged reference only.

## 1. Rank-distance lower bound and care-set search
For b fixed arbitrary-data linear branch maps A_i, define D = sum_{i<j} rank_GF2(A_i-A_j). Common invertible linear updates preserve D. Each conditional invertible rank-one update separates at most floor(b*b/4) pairs; for separated pairs the distance can increase by at most one. Thus the number of conditional rank-one updates is at least max(max pair rank, ceil(D/floor(b*b/4))). This is a derived restricted model, not a claim that the upstream OpenAI paper directly proves a GVQCC paid lower bound.

Actual operation windows (zero-based, right-exclusive):
- [640,726): 12 data wires, 11 distinct branch maps, D=392, max pair rank=9, lower bound 14, actual 14 CSWAP.
- [20184,20205): 5 data wires, 8 distinct branch maps, D=88, max pair rank=4, lower bound 6, actual 6 CSWAP.

Additionally relaxed arbitrary-data equivalence using full legal-domain branchwise equality classes. Enumerated 54,232 deduplicated reachable permutation sets across four connected components, through one less than existing number of optional transpositions. Allowed arbitrary common starting permutation and arbitrary branch-specific binary switches. Zero feasible relaxed solutions. Depth counts:
- 5-wire terminal (6 gates): [1,10,75,430,2110,8720]
- 3-wire prefix (3): [1,3,6]
- 4-wire prefix (4): [1,6,27,76]
- 5-wire prefix (7): [1,10,75,430,2110,8720,31420]

No lower bound claimed for cross-component nonlinear resynthesis or differing output boundary.

## 2. Whole-tape phase-polynomial MILP
4abc = a+b+c-(a xor b)-(a xor c)-(b xor c)+(a xor b xor c) mod 8.
For live CCZ i, binary x_i chooses 7-term expansion. For guarded parity group f, binary y_f is odd coefficient and integer z_f absorbs pairs. Constraint sum_i n_fi*x_i + n_f,old = y_f + 2*z_f. Minimize -4*sum_i p_i*x_i + sum_f p_f*y_f (T units); p is exact BDD probability of guard under independent fair HMR coins. Exact symbolic predicate fingerprints over full legal x and formal coins; repeated/zero groups checked by exact bitset equality on selected candidates. Both HiGHS solves returned optimal with no selected replacement. Serialization roundtrip reproduced each input's SHA exactly. No improvement. Further optimistic MILP on inlined2 allowed complement-equivalent unguarded parity groups and arbitrary guard aggregation, ignoring causality and global-phase compensation. 31 duplicate groups; optimum delta 0 T units. Hash grouping for this relaxation is not a general formal proof. The negative result is specific to this dictionary; arbitrary phase-polynomial synthesis is not excluded.

## 3. Reproducibility and restrictions
Local reproducibility ZIP: GVQCC_InvSqrt36_actual_global_optimization_20261213.zip, SHA256 76ed0ce0c6eb017a52e1ef837fa744df804aad9b709610de2a0b4fcecfaa7ba8. Contains real KMB inputs, all executed Python scripts, receipts, original NOTICE/LICENSE and old receipts marked prior. No new improved KMB.
Vercel persistent sandbox denied (snapshot storage); nonpersistent sandbox denied (Hobby usage limit). Local environment has no kickmix. No official verifier run, no Chemistry/DQI experiment in this run, no changes to competition submission.
Do not repeat fixed-boundary CSWAP search or seven-term expansion dictionary without changing architecture. Do not infer full-circuit optimality.
