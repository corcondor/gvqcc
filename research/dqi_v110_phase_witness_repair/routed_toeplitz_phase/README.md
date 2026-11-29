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

## Physical admission audit on exact #385, not a component extrapolation

Rebuilt the `#385` pre-DCE and post-DCE tapes byte-for-byte using the #389 archive. The audited 900Q post-DCE raw digest is `9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9` (868,033,295 instructions, 317,980 static paid). See exact30_rebuild.log and the streaming recipe; this commit does not redistribute the input/output tapes or fixture data.

Two complementary lifetime scans find no eligible physical replacement among 310,687 unconditionally executed CCX origins within their scopes. The first checks a phase-observed matching uncompute or an HMR endpoint while producer controls still exist, allowing taps inside nested scopes. The second allows operand mutations, provided HMR can be moved before the producer without crossing another reset/HMR, clobbering a classical observer, or crossing a target read. The scanner also reports bare resets separately; their hidden coins are not substitutable by the stated rule. Six positive/negative scanner fixtures and 384 native paired transformation lanes pass. These are conservative scans of those contracts, not exhaustive impossibility for jointly resynthesized blocks.

An additional #388 reset-safe witness scan reports zero single-wire or parity product replacements on #385. Its abstract plan shows 1,399,825 fewer operations at unchanged static paid; no generated version of this plan is used for the following native baseline. None of the local savings is subtracted from the full DQI cost.

On the fixed 2,048-shot official-source sequence (seed 20261129, batch 256), native #385 returns **316,097.6884765625** mean paid and zero value/phase/mask failures. Its output digest exactly matches the previous adopted Gray128 2,048-lane replay. That comparison gives **+9.3671875 paid/shot** versus the independently remeasured Gray128 reference (316,088.3212890625). The CCX decrease on that panel is more than offset by extra CCZ, so the lower static paid count is not a lower execution cost. This is a same-seed diagnostic, not the standard 102,400 hash-seeded evaluation or Kaggle.

Independent native replay of the four archived panels (1,312 shots) agrees with the inherited result: all 144 zero inputs have correct phase on this archived seed, both 512-input ordinary and batch165 panels pass, and dense144 retains 68 restoration errors. Dense also has 39 raw phase mismatches, all on lanes already failing restoration (zero additional phase-only errors). On the identical archived KickMix input and coin seed in the preceding Gray128 run, the zero panel had 64 phase mismatches, and the dense panel had 68 restoration and two additional phase-only errors. The observed ordinary cost rises from 161,858,130 to 161,862,915 paid over 512, or +9.345703125 per shot. Do not mix those counts with the C++ RNG replays.
