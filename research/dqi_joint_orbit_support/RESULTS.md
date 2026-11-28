# Gray128: fixed invariant orbit + phase frame + exact-support anchor search

Research only. The baseline is the adopted Gray128 raw KMB SHA256
429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.
Integrates the six #362 phase-frame mux replacements with #360/#365 fixed
invariant orbit search. Then performs a new two-level classical search
(32 fixed design-seeded anchors, 512 partners each, exact support evaluation
over all 4025 rows). This is not a new independent saving on top of #365
or #363; these searches can overlap. #363 has stronger separate-panel
reported executed-paid reductions; no matched superiority claim.

## Mathematical admission

Write the regular affine guard rows as
r_i + lambda + M_(c_i)^T mu. With K=2131, the fixed orbit is
nu=lambda+M_K^T mu. For any nonzero slope mu, regular zero count is
the multiplicity of mu among M_(c_i+K)^(-T)(r_i+nu).
The exact fixed-orbit search sorts all 4025 slopes plus zero padding,
rejects zero mu, and replaces the incumbent only for strict support gain.

For the unrestricted search, each anchor a proposes a line through
(c_a,r_a), by sorting 512 independently design-seeded partner slopes
M_(c_i+c_a)^(-T)(r_i+r_a). Candidate generation is heuristic, NOT
an approximate phase/zero test. The chosen nonzero slope is then
evaluated against all 4025 rows and accepted only when its exact
support exceeds the incumbent by at least two. Because the #357
guard model consists of 4025 regular weight-11 predicates and one
additional weight-11 predicate, two additional regular zeros guarantee
at least 11 fewer executed paid operations in this guard family even
if the extra predicate becomes active. This conditional cost theorem
does NOT prove that all other parts of the circuit are equivalent
or that unrestricted gauge changes preserve phase on all fault states.
The new Lean file proves the linear invariant law and the count/weight
admission inequality, not the entire physical tape.

## Full physical results

Base: 900Q, 317994 static paid, 437614889 instructions.
#362 mux: 900Q, 317958 static paid, 437616369 instructions.
Fixed joint: 900Q, 317958 static paid, 450606449 instructions,
844887 classical bits. Raw SHA256
7796e1d0321d4dc00bf4fd54b7c6fc9c0e753052d4a99e393487383e991c9948.
Aggressive joint: 900Q, 317958 static paid, 499667126 instructions,
844935 classical bits. Raw SHA256
7ad8939ec699aa7db96f2f9855ac13da98baa3852a79a561979b8a67d57c0f6a.
Zstd SHA256
da5df6e5c8bb637a769020f64a5a558db7cce8e964994cd33d89984f8b82266b.

Paired native C++ replay on the same 512 ordinary + 512 stratified inputs:

| panel | baseline | fixed joint | aggressive joint | union errors (all) |
|---|---:|---:|---:|---:|
| ordinary512 |161828364|161828342|161828243|0|
| dense/stratified512 |161861247|161861236|161861170|251|

Fixed orbit: total -33 paid. Aggressive: total -198 paid vs baseline,
-165 vs fixed joint; 12 improved lanes, none worsened, max saving 33.
All final 900 wires, phase and 49140 public mask bits byte-identical
on all 1024 cases. Existing 251 dense/stratified failures remain.
No new union failures. Ordinary mean 316071.0234375 -> 316070.787109375.

Actual KickMix 1.0.0 on full serialized tapes with scope-neutral splits:
- Fixed joint: 512 paired shots, exact output/phase/public-mask match,
  paid unchanged (161855136 total for both).
- Aggressive joint: 128 ordinary + 128 stratified, all output/phase/public
  mask bits match; paid 80931400 -> 80931356 (-44, three improved lanes,
  none worsened). Ordinary mean 316173.2421875 -> 316172.984375,
  union ordinary 0, stratified 71 unchanged. No forced coins/postselection.
- The aggressive 1024-shot SDK run timed out after its baseline; do not
  claim a completed 1024-shot SDK comparison.
- 102400-shot official verification not run. No official score/submission
  claim; preserve adopted baseline. The additional 62,052,237 instructions
  relative to adopted may be material to runtime.

## Additional cubic search

33 phase-affine blocks, 693 CCZ terms, 93460 same-guard triples.
84 triples have cubic support dimension <=6; all their decomposable
exterior-form decompositions of rank <=2 were searched with zero hits.
All others have support dimension >=7, excluding rank <=2.
This is a restricted three-to-two obstruction, not a global lower bound
or an exhaustive search of arbitrary cross-scope/high-order rewrites.

## Artifacts

Actual compressed aggressive full tape and reproducibility ZIP delivered
in conversation. ZIP SHA256
631672cb555299eac0b039056b2928c8d9ca5defd00649b1b3efff9ae1a74b75.
ZIP contains physical mux plan, extract/serializer/replay sources,
lane counts, reference fixture, SDK split/replay source and receipts.
No merge. No official score improvement established.
