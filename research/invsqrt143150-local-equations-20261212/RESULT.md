# 36Q / 1431.50 paid — local equation obstruction (2026-12-12)

**Research only. No adoption, no competition submission, no official verifier run.**
Original circuit builder: Syed Asad Ali; inherited Apache-2.0 NOTICE/LICENSE apply.

## Pinned reference
Actual KMB: [reference33.kmb](../invsqrt32-arithmetic-fanout-20261212/integrated/reference33.kmb).
Parent commit b14638539a364ef93a3ffb22faac3fb01cf20d57.
SHA256 8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407.
Git blob 3ce4fe07bc35f2cae975a126faf5e0e3dfdef180; local binary verified.
36Q, 33 general angles, Epaid 1431.50, ET 5.50.
Previous official cost 60073.74452 default / 60073.72585 notebook (not rerun).
Keep this circuit as the verified reference.

## Negative candidate, not a competitive improvement
Isolated zero-based patch groups 2 and 4 from previously rejected library donor ba5852553a50d7f242b78af6500c11e940411dd54c6153d3b8c1675308312b82:
parent half-open [11288,11403) <- donor [11391,11503);
delete parent [34765,34770).
Candidate SHA256 7e380decc4b6488297c6a81e3aa1926eeab4ed1cc0f6d63f196d524d84cc3918.
Epaid 5725/4 = 1431.25; E(CCX)=1373.25, E(CCZ)=4, E(CSWAP)=54, ET=4.5.
Independent exhaustive INPUT comparison (one measurement history, seed 7; not official):
3,133,452 inputs; parent and candidate restore errors 0; general predicate difference at x=1,3; Z8 sign difference at one input; union 2.
Sampled Epaid parent 1431.493754810988, child 1431.2438215105897.
A second full history did not finish. No claim of correctness.

## Distinct local equation method
Previous PRs #612 #614 #640 #679 dealt with carry gauges, lifetime, adaptive DP, and restoration tensor overhead. #471 #475 address rank-metric switching; #484 HMR basis/temporal corrections; #472 backward affine defect transport; #615 #616 persistent phase product banks/frames. This experiment analyzes exact local predicate equations at a fixed seam rather than changing rotation counts.
At candidate cut 11342, 38,440 input samples seed17 give affine input rank 36 (constant + 35 independent functions), union with the two desired rotation predicates F,G rank 38. All degree <=2 evaluations give 631 columns, rank629, kernel dimension2. Neither G nor F xor G belongs to the quadratic span. The four quadratic representations of F have polar matrix ranks [4,4,4,4]; a product of two affine forms has polar rank <=2. Thus no two rank-one product gates (including affine-conjugated CCX/CSWAP) with free affine transformations can produce BOTH exact predicates at this fixed boundary, absent extra nonlinear/measurement effects. This is a finite witness obstruction; not a bound for changed input frames or phase-equivalent alternate predicates.
On a separate 72,429 input panel the second rotation residual at cut 11376 is q28 AND (q19 XOR q20 XOR q34), with x=1,3. This gives a two-leaf coherent correction tree but is not a free classical branch; no affine repair and no tested classical guard split. A Z/CZ sign repair alone cannot fix an arbitrary-angle predicate.

## Other results
- 155 purely data windows / 514 paid: rank-gap scan. [20988,21135) has 6 CCX, bound 3. In its restricted 9-dimensional shared-span final 3-product seam, 130305 factor pairs, 43005 quotient classes, no two-product representation. Do not infer global minimality.
- HMR garbage basis lattice at [34101,34140): 67 subspaces, 240 edges, 100 quadratic edges, min nonquadratic edges 1. No certified paid gain.
- CSWAP: 54 total (14 early, 12 central, 28 tail). All 63 nonempty subsets of six central forward/return pair deletions fail on 10726 input panel. In arbitrary independent 24-data-bit, four-control-case fixed-map model, pairwise difference ranks all 12, sum72; each rank-one gated update contributes at most4, hence >=18 paid in each central fixed map (6 CSWAP+12 CCX). This bound is model-specific, not a general lower bound for redesigned arithmetic.
- Nine Z_POW operations in [24439,26229), seven T and two S with common guard, reduce on 21438 sampled lanes to a sign-only residual (9744 nonzero; no odd or quarter turns). No quadratic repayment at 929 tested causal cuts or in 33-cut joint dictionary. Do not claim T savings.
- 1718 later causal cuts / 1002535 quadratic columns: no fit for local cubic sign debts; no universal nonexistence claim.

## Next mathematical target
Change the seam itself (earlier intermediate products and later HMR together); solve the joint data/phase equations with weighted cost E[CCX+CCZ+CSWAP+T/4], width <=36 and fixed angles. Do not rerun the two-product fixed-boundary search or paired-CSWAP deletion as if novel.
