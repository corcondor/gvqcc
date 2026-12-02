# Balanced adjoint phase repayment, q36c — research only

Pinned q36c SHA256 3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f. Uses the actual public weights and polynomial degrees recovered in #596/#598. #599 remains the integrated complete-circuit research reference; this branch does not modify it.

For a classical HMR mask M of the transfer matrix T=R L, the repayment is the binary pairing <M,RL>. It is bilinear in the two live split banks and can be represented by a GF(2) rank decomposition, with a CZ between linear parity coordinates per rank-one term. This prices **only** the bilinear phase, not generation or restoration of those banks or placement of parity coordinates on physical wires. The first public weight is factored out of column two as in #598. No sampled predicate replacement.

The executable model checks all cuts of 3–11 terminal steps, 24 factor/mask trials per length, including zero factors: 1,296 exact arithmetic and phase comparisons, zero mismatches. Three binary-matrix certificates reconstruct every row of their rank decompositions. For six steps the best balanced cleanup model is 173+20=193 field products versus original 189 (168 extra modeled CCX); retaining a three-step prefix history would reduce this optimistic model to 173+10=183 (252 modeled CCX saved). Eight steps gives 205+38=243 versus 244 (42 modeled CCX saved). Eleven steps with a retained nine-step history and two-step suffix: 268+3=271 versus 319 (2,016 modeled CCX saved), but its retained history alone is 1,128 bits.

These are optimistic model counts. All local predecessor coefficients must remain available to implement HMR cleanup without paid recomputation. Forward intermediate erasure, storage for input-derived entries, output/transfer columns, parity transforms and physical placement are not priced. #598 certified only 47 zero wires at the six-step entrance, nine untouched zero wires. No admitted physical schedule, no KMB, no KickMix score, no adoption. A favorable model is not an executed-paid improvement.

Run: node research/q36c_balanced_phase_adjoint/experiment.mjs
Lean: lean research/q36c_balanced_phase_adjoint/Phase.lean
References: Streaming Regev (arXiv:2610.06733); Parallel Spooky Pebbling (arXiv:2510.08432); #596, #598, #599. Preserve original donor Apache-2.0 NOTICE.
