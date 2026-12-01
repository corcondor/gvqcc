# r3262: two-coordinate affine dual gauge (research only)

Baseline: #447 score 33.343589, DQI SHA prefix 24e9d894b98af548, InvSqrt cd60b936c9354d85, Chemistry submission d7d11b7d4fecb8b6. No exact binary recovered; older archives rejected by digest. Kaggle notebook: https://www.kaggle.com/code/geocpuresearch/gvqcc-claude-v-r3262 (not accessible from current runtime). No merge/submission.

For all 4095 nonzero field points x, represent public bit masks in trace-dual coordinates W(x). For G(x)=sum_{k=1}^{70} g_k x^k, phase Tr(sum e W) equals Tr(sum e(W+G) + sum g_k S_k). Let H vanish at 68 distinct anchors and P be the interpolant of W(x)/x at these anchors. Search G(x)=x(P(x)+H(x)(a+b*x)), where degree <=70. Choose b from a mixed pair-derived/random slope portfolio and a by exact histogram of residual ordinates. This avoids repeating the quantum decoder for each gauge, but a classical physical selector and ABI verification remain necessary.

Local independent Python/NumPy experiment: GF(4096) modulus 0x1053, primitive element 2, all 4095 positions, 128 uniform public masks per experiment and eight error weights (0,1,2,7,17,29,34,35) per mask; exact syndrome phase checks:
- seed 3262, 64 sampled slopes: mean zero masks fixed70 70.9765625, one-axis 75.2421875, two-axis 76.171875; 88/128 strict improvements over one-axis; 1024/1024 phase checks pass.
- seed 3263, 256 sampled slopes: 71.203125, 75.1484375, 76.8359375; 117/128 strict improvements; 1024/1024 phase checks pass.
These counts are logical zeros, not measured gate savings. No full KMB, no cost reduction, no native verification, no new score. Additional two-coordinate improvement is too small alone to justify a high-cost selector; not adopted.

Lean checks finite XOR sum transpose and phase identity, anchor preservation under stated algebraic assumptions, and conditional width score inequality. It does not prove field implementation, complete physical circuit, or official score.
