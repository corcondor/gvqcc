# Phase-only Toeplitz: routed in-place factors and measurement-stream fidelity

This is a component upgrade to PR #387 and a separate physical-lifetime census. It does not assume invertibility or remove any of the full decoder's error checks.

Given the exact binary rank-42 identity (ab=\sum_t L_t(a)R_t(b)V_t) used by #387, swap the finite sums in `<m, T(a)b>`. For each rank term, evaluate its left and right linear forms into one in-place pivot per word and apply a classical-mask-controlled CZ to each pair. The same classical parity is reused for all pairs with the same output index. Group terms that permit the same pivot pair. To go from a previous to a next form, XOR only their symmetric difference into that pivot; do not unwind the entire frame between terms. Group exits restore every operand bit. Route search changes only instruction order and pivot frames, not the 42 terms. Inputs are disjoint live a/b words, with a classical mask and one clean private classical parity bit; no quantum work bit is added. The exact 144 field coefficient check is inherited from #387. The direct polynomial reference in the replay is implemented separately.

| Native 900Q component | Instructions | Paid | HMR |
| --- | ---: | ---: | ---: |
| #387 interpolated phase-only observer | 298180 | 0 | 0 |
| Direct grouped frame per term | 25912 | 0 | 0 |
| Delta-routed shared pivots | 15883 | 0 | 0 |
| Interpolated compute / observe / uncompute, plus observable HMR | 524457 | 2772 | 3565 |
| Routed phase / preserved RNG consumption, plus observable HMR | 19649 | 0 | 3565 |

The delta-routed observer uses 4,284 CX, 6,426 guarded CZ and 5,169 classical instructions, plus four extent ops. In the last row the donor's internal coins are unobservable. Replay exactly 3,564 private HMR draws on a known-zero private qubit and clear the sink. The next observable HMR still receives exactly the original coin under the same native seed. A complete-tape splice must preserve more than a count if it has live interleaved measurement consumers, an external classical mask depending on private coins, a different condition, or an uncleared ancilla. The envelope reproduced both measurement and its conditional phase for all 512 inputs at each of three seeds, including singular coefficient matrices. It is not an already located site in the full DQI decoder.

Lean proves eight local Boolean laws, not the full code equivalence. Native KickMix 1.0.0 replay covers ordinary and dirty workspace inputs; see receipt.json. Provenance: [#351 exact multiplier](https://github.com/corcondor/gvqcc/blob/c54ba3090300c695aded879e9429e5acd21f1c86/research/dqi_frobenius_packed_return/rank42.py), [#387 interpolation and SDK comparison](https://github.com/corcondor/gvqcc/pull/387), [#389 reconstruction recipe](https://github.com/corcondor/gvqcc/pull/389).
