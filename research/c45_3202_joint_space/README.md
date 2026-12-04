# C45 3202: joint-space synthesis audit (research only)

## Status

Pinned parent: [86c0abc](https://github.com/corcondor/gvqcc/commit/86c0abc609312096758b111f88ef4341ef098e4c), PR #639, candidate.zip Git blob `9297ba76e9c5312806ac3d2a4c853e0d5b23fb75` (1,670,621 bytes).
No lower-paid candidate was produced. **3202 paid/pass remains the verified parent; 128Q ANGLE / 405Q whole.** No new official score, Lean run, KickMix run, merge or Kaggle submission. No changes to parent circuits or NPZ.

Actual tests below were executed on the downloaded ZIP in an independent JavaScript BigInt evaluator, with both legal directions packed into 2438 bits. `audit.py` is a Python reproduction port of the trace, rank and triangle algorithms; the port itself has not been run against the archive in this environment.

## Reproduction

```bash
python research/c45_3202_joint_space/audit.py research/c45_3215_to_3200/candidate.zip --triangles --frames
```

The input Git blob digest is printed. The command is a diagnostic, not an official evaluator or native KMB emitter. See original parent NOTICE and licensing files for upstream circuit provenance; no third-party circuit has been reattributed.

## Executed measurements

- All 15 KMBs, 711491 instructions, 3202 CCX, 1526 HMR: exact 36570 legal bank transitions, 3720388 phase coefficient/address comparisons; zero value, workspace, address or phase mismatches.
- 0 single CCX affine substitutions, 0 identical historical product duplicates, 0 direct affine HMR erasures.
- 1676 terminal products, each bank's terminal products independent modulo its initial and all nonterminal functions. All terminal fanout masks distinct within their own bank.
- Bank 0: history-dependent CCX at zero-based instruction 54877. Bank 5: 53064, 53675. Removing them without resynthesis fails. For the fixed product list and order, data demand peak affine rank 130 / 131 (129 / 130 physical Q); adding original phase requirements does not reduce these peaks. Forty reverse-greedy topological orders per bank did not meet 128Q.
- Exact rank-valid basis exchange sets: bank 0, 66 sets (65 cyclic); bank 5, 3284 sets (3283 cyclic). The two surviving acyclic sets are the original late-dependent product removals, not width-feasible circuits.
- Under fixed terminal controls and residual output, the rank beyond address/constant and all word tags invariant under every terminal fanout is exactly 82 for each of the 10 ordinary banks. The corresponding ranks for banks 0/1/5/7/11 are 147/140/137/140/139, vs 148/140/139/140/139 existing nonterminal products. This is a bound in the fixed-terminal model, not a lower bound on all circuits.

## Three-to-two terminal fusion

If output masks satisfy u+v+w=0, then

    u*p + v*q + w*r = u*(p+r) + v*(q+r).

Use the quotient by the stable cache space V. For each fixed left factor a in V, solve the linear equation

    [a*b] = [p+r]  in F_2^2438 / V

for b in V (right factor unrestricted within the whole space). An affine correction h in V then gives p+r=a*b+h. Both sums must have certificates for a 3-to-2 rewrite. The historical cache space is a relaxation of the actual instantaneous physical span, so even a hit would still require placement and native replay.

The tested left factors were the actual control functions, basis vectors, and pairwise address-bit XORs, normalized modulo the constant. Results:

|Bank|Triangles|Pair targets|Left factors|Solved targets|
|---:|---:|---:|---:|---:|
|2|37|111|538|0|
|3|32|96|530|0|
|4|39|117|538|0|
|6|27|81|539|0|
|8|41|123|539|0|
|9|34|102|527|0|
|10|35|105|527|0|
|12|31|93|540|0|
|13|41|123|527|0|
|14|42|126|529|0|
|Total|359|1077|5334|0|

574284 left-factor/target tests. Zero certificates in this search family. Not an exhaustive proof over every possible left factor.

## High-coordinate completion: fixed words, enlarged objective

Prior #638 minimized the mixed+affine rank for a partial high-column matrix. Extend its nested-care completion with the pure high terms D(0,y), the free affine high coordinates, and word tags invariant under the bank delta and constant on each low fiber. Because valid addresses form the prefix 0..1218, projecting onto a coordinate subset yields nested low-prefix care sets for all the tested splits.

If known prefixes are nested, choose columns in decreasing known length. A column increases minimum possible completion rank exactly when its observed prefix is outside the span of the previously observed prefixes at that length. Earlier unknown suffixes cannot affect later (shorter) constraints. This gives the exact optimum for the particular augmented partial matrix, not a multiplicative-complexity or paid bound.

Evaluated 550 coordinate subsets per head (2/3/4 low bits), 2750 total, plus 2450 structured-seed cases. The quotient ranks after removing free high affine and invariant-tag directions:

|Bank|Low (4,5,6)|Low (4,5,8)|Best 3 low bits|Best 4 low bits|
|---:|---:|---:|---:|---:|
|0|138|125|120|68|
|1|135|120|117|67|
|5|134|120|116|67|
|7|136|121|118|67|
|11|135|120|117|67|

Selected 4-bit charts: bank 0 (0,2,3,4), banks 1/5 (0,2,4,5), banks 7/11 (0,3,4,5). In each selected chart, a 3+4 partition of the high coordinates admits all 15 nonlinear single-group monomials with no increase in the optimal augmented rank. Example high 3-bit groups: bank 0 (1,5,7), banks 1/5 (1,3,7), bank 7 (2,6,7), bank 11 (1,6,7). The remaining high coordinates form the other group. This is an embedding result; it does not make those monomials free and does not include the true quadratic high correction induced by the eventual mixed cover. The number of mixed products can increase with four low bits.

A separate replay-derived fixed-terminal transport test tried all 330 low-4 coordinate choices for each rank-slack bank 0/5. Generating every separable monomial plus missing directions required at least 162/157 new independent directions in the best tested charts, exceeding the respective 148/139 nonterminal products. No fixed-terminal cache replacement adopted.

## Joint synthesis formulation

Work on the legal paired function space, not independent address/output approximations. For a chosen new generating set, use a topological schedule and project all future data requirements into the already-created basis. The rank of that future demand space (including constant) minus one is a necessary live width for this representation. The ordinary bank rank-82 result and the 129/130Q replay-derived peaks explain why basis exchange alone fails.

A new mixed cover must jointly choose:
1. the low-coordinate subspace and nested high-column extensions;
2. output masks and paired mixed factors (matroid parity framework from #639);
3. the pure high correction induced by those factors;
4. actual products generating the resulting high space, using recursive structured seeds;
5. topological order, affine physical placement and phase-erasable HMR scheduling.

A candidate must beat the original paid total without increasing the width or changing the legal output mapping; then the actual KMB must pass independent replay, Lean, KickMix and official checks. Rank reductions and relaxed covers alone are not accepted.

## Historical integration

- #174 protected outputs and quotient/unused cells.
- #175 original wired loader, dead-word revalue, block parity and boundary reconstruction.
- #177 adjacent-bank joint synthesis.
- #406 dynamic sign gauge / bilinear product.
- #407 legal-state linear relations.
- #422 time-dependent affine coordinates and historical quotient.
- #431 tensor/transition co-synthesis.
- #634 distinction between abstract product reductions and realizable physical schedules.
- #638 nested completion, unchanged-paid 610083-instruction candidate (independent replay only).
- #639 verified 3202 baseline and 95-product head mixed cover.

Separate research branch only. No changes to the official parent, no external submission.
