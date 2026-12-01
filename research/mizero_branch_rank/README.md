# Exact #466 baseline: branch-linear rank and joint phase quantization

Owner-selected research base: `4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd`. Do not revert to c04 or change DQI. Official score reference unchanged; no merge or submission.

## Full-circuit integration

Stack #462 never-written classical guard b2124 pruning onto #466. Result `1dea9641abd86406957e345a9d5dfe98355262d5c3425989d2fd56409ccb8a29`, 36Q, 35306→35301 ops, 1753→1751 static paid, 1692→1691 CCX; HMR 1598 unchanged. Local paired full-domain replay 2×3133452 inputs, all restored, phase and rotation predicate mismatches zero. Two seeds 334147 and 65961: baseline and candidate paid totals exactly 4496539484 and 4496491722 respectively. This is only a score-neutral integration, not new executed-paid savings.

## New architecture experiments (restricted models)

- A controlled rank-one shear changes at most four of six unordered branch-pair rank distances for two fixed selector bits. For branch matrices A_i, a necessary lower bound in this model is max(max_ij rank(A_i-A_j), ceil(sum_ij rank(A_i-A_j)/4)). Free common affine basis transformations preserve these distances. Not a general lower bound on arbitrary circuits.
- Exact GF(2) branch scan: 2,549 control-pair/window choices; 47 have affine branch maps; zero have rank-bound slack. Single-control maximal windows: 14, zero rank savings. All 54 actual CSWAP sites were additionally screened for affine difference on 16,384 lanes, zero fits.
- Full-domain fixed-point extraction from #466 (3,133,452 inputs; one HMR history per input) yields independent mean paid 1435.003257110688 and min remaining 58,803,256 in 2^-64 turn units. All restoration zero. To reach cost 60000 under the known cost approximation with 33 general rotations and mean 1434.99709, margin must exceed about 114,150,841 units; 32 rotations need about 37,402,571 units.
- LP relaxations on critical subset: 35 monotone partitions of the 3 smallest bits into 4 arbitrary levels; 9 4-bit partitions into 8 levels; best upper margin -37,737,186 units (4-bit). Next 384 context-conditioned roundings (6 higher-bit contexts, 64 odd-code direction masks), best upper margin -38,627,326 units. Arbitrary level relaxation is more permissive than sums of two/three angles, so these tested models do not supply feasible circuits. Numerical LP results are not formal infeasibility certificates.
- Extra nonlinear rounding feature search: 100,765 distinct sampled XOR/AND feature columns at temporal cuts; 90 top dual candidates refitted. Best upper margin 80,497,772 units with an extra rotation, below 326,542,222 required for 34 rotations to achieve 60000. This is not a global bound on all feature columns. No new physical rotation circuit accepted.
- Lean local laws for Fredkin-as-shear and maximum four cut crossings; no formal whole-circuit proof. Official evaluator not rerun; no claim of score improvement.

References: Yang and Yuan, MBUndo (arXiv:2611.02345); Jeon, Huang and Cai, Measurement-Based Uncomputation from an Error Correction Perspective (arXiv:2609.31605); Amy and Ross, The phase/state duality in reversible circuit design. Upstream attribution and Apache-2.0 inherited from #454 and #466.
