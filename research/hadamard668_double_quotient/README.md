# Hadamard 668′ × GVQCC: double quotient and mixed-fibre audit
2026-12-05 JST. Research only, no merge, no Kaggle submission. No new KMB, native paid improvement or official PASS is claimed.

Sources: [Hadamard construction §§3.2, 4.4, 5.6](https://hexagonmath.org/2611.00637v1), [#637](https://github.com/corcondor/gvqcc/pull/637) (1e6f6a4dfa3d7aea22e114c9b6d7794d488d3c87), [#620](https://github.com/corcondor/gvqcc/pull/620) (436e90528fa12c7bc86eccbe5b0201429904b1d1), [#634](https://github.com/corcondor/gvqcc/pull/634).

## Actual C44 output data
Fetched row77_subsets.json, mixed139.json and mixed363.json from the pinned #637 evidence. Reconstructed all 525 output bits for every one of 32 selector assignments without discrepancy. Distinct nonlinear ANF monomial counts 11,3,1; exact shared AND minima 6,3,1 (dimension of output truth-table span modulo affine functions is a lower bound and attained). These are compile-time selector response circuits, not new physical KMB savings.
For row77 4,480 complementary-plane/anchor combinations give mixed residual ranks 5 (768) or 6 (3712); minimum nonzero mixed boundary entries 5 in the selected rank-5 case, instead of 9 in the natural split. Six-AND recipe (x0..x3):
g0=x0*x1; g1=x1*x2; g2=x0*(x2+g1); g3=x3*g0; g4=x3*(x0+x1+x2+g1); g5=x0*(x3+g4). Addition is XOR. Every output is affine in inputs and these six products.

## Actual GF(2^12) tensor
The 42 normalized masks shared by the 567 products reported in #620 form 14 full GF4 dual-action orbits. omega=70 in the 0x1053 polynomial field representation. Recovered exact output coefficients. Verified 144 basis pairs for the summed tensor, 4032 equivariance checks of individual orbits. This is still 42 Boolean products, not a reduction to 14 paid.
GF64 tower decomposition: alpha=2, alpha²=396+196*alpha with both coefficients in GF64. Cross-output rank for the lower/upper polynomial-coordinate 6+6 split is 11; for GF64 plus alpha*GF64 it is 6, the minimum possible for a 6+6 split. The tower Karatsuba identity was checked on all 144 basis pairs. Rank 6 is an algebraic boundary dimension, not a physical-qubit saving.

## Restricted GF4 projective search
All 1365 projective linear forms; 20 rank-one tensors inside the original GF4 tensor span, 14 existing and six extra. Exhausted 77,520 internal substitution/deletion sets and 792,974 one-external-direction substitution/deletion sets (not mixed with additional internal terms); no 13-term construction.
Two quotient directions: output-rank lower bound excludes at most six new terms. For seven new and eight removed, exactly 19 eligible deletion sets, 465,284 augmented quotient planes, 44 full combinations and zero solutions. Eight or more new terms, higher quotient dimensions and nonsymmetric tensors are not covered. Not a global rank lower bound.

## Verification and physical next step
All above integer tests executed. Lean and KickMix absent in this runtime; local finite certificate source prepared but not run. No full KMB re-emission. Full #634 per-site traces/generator are not present in accessible PR. To address its 415 blocked substitutions, construct the live-span/phase-observable quotient of each actual site and use GF4 orbit and GF64 boundary structure for time-dependent basis transport, not another isolated linearization. Each replacement must be physically realized and checked by Lean, matched KickMix and official verification before promotion. Preserve upstream Apache-2.0 notices and attribution.
