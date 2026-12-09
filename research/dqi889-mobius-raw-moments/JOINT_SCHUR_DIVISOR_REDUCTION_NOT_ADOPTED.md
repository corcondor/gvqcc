# Joint symmetric Schur / divisor spectral decoder, 2026-12-09 — NOT ADOPTED

Reference: PR #678 head d8876ab25568b194846472fd8b7a3cf83b53dc05. The later 23aef577 full-tape research has 7,058,436 short static paid and incomplete official measurements; it is not an eligible <=285k parent. Work here continues the preceding direct integer-theoretic CPU experiments, not the 316k or high-cost full decoder. The 17085402 release source and exact full KMB could not be retrieved locally. No parent bytes were modified. Native KickMix / Lean / new KMB / official salt tests have not been performed.

## Results on the identical 144-case panel

| algorithm | mean counted field multiplication calls | official-weight reweighted synthetic mean (NOT official) |
|---|---:|---:|
| direct_phase_closure | 15751.3125 | 32314.7148 |
| symmetric_mobius_phase | 12241.2222 | 25690.7365 |
| direct_divisor_spectrum | 5835.9167 | 10091.7705 |
| recursive_symmetric_inverse_phase | 5167.0764 | 8837.8390 |
| fixed_degree_divisor_phase | 4882.4931 | 6324.6739 |
| joint_rank_solve_divisor_phase | 4436.6250 | 5340.9672 |
| joint_rank_radix_phase | 2860.3472 | 3671.9672 |

All seven variants returned exact phase on 144 synthetic raw inputs (4 cases per weight 0..35). The reweighted mean uses the verifier's public tridiagonal eigenvector weight distribution, with only four synthetic cases per weight, not 102400-shot measured paid. Counted products include some zero/unit and fixed-scalar operations; independent reference tests, fixed GF(2) maps, squaring, public classical mask preparation and final trace-bilinear contraction are excluded or separately recorded. CPU branches, inversions, controls, reversible data retention and uncomputation are NOT gate costs.

The final hybrid gives 81.84% fewer counted products than the preceding direct phase closure, but its 3753 calls for each weight35 case (2298 joint rank solve, 35 annihilator-equivalent coordinate conversion, 559 radix numerator, 861 reciprocal) are still far from the target. New independent 631-case leading-zero panel has 0 phase, rank and annihilator errors; all weights and all possible leading zero lengths up to w-1, seed 0x9f27b41d. Maximum 3774 calls. This is CPU verification, not Native KickMix.

## Exact algebra

H = V diag(a_i) V^T with a_i=e_i x_i nonzero on distinct nonzero roots. The symmetric Cauchy coordinate chart represents the Hankel matrix by a rank-two displacement plus its diagonal. A scalar nonzero diagonal pivot or a nonsingular alternating 2x2 pivot ensures complete rank revelation, including singular leading minors. For a nonsingular symmetric principal block B in characteristic 2, let u=sqrt(diag B) componentwise. Then for any v, v^T B v=(u^T v)^2, and sqrt(diag B^-1)=B^-1 u. Thus a Schur block can transport only the two displacement generators and one square-root diagonal vector. Cross products use fixed Cauchy denominators and a shared 3-RHS tensor. The recursive inverse is again a symmetric Cauchy displacement. The joint solve avoids constructing a full inverse at the top and avoids the second size-r factorization.

The fixed-size 35x35 system Hc=b, b=(s35,...,s69), is always consistent on legal inputs. V has full column rank r, hence every solution gives a monic degree35 annihilator vanishing on all true roots, even when r<35; no assumption that the padded polynomial is squarefree. This is still locator-equivalent nonlinear information.

Direct divisor variant: N=m*q, h_j=X^(mj) in the quotient, and S(z)=P(z)/D(z). With C_k the public trace-dual mask coefficients, phase = Tr(sum_j sum_l (h_j)_l sum_{k=0}^{m-1} C_{mj+k} s_{k+l}). For degree35 the policy selects m=455, q=9. Powers are grouped by exact multiplicative order via arithmetic Mobius, and all coset rank recovery is eliminated. The genuine divisor spectral variant is distinct from the faster radix hybrid.

Hybrid: S=P D^(2^b-1) (1/D)^(2^b). For B=8 write A=P D^7, G=1/D; phase is Tr(sum_{i+Bj<N} C_{i+Bj} A_i G_j^B). Compute the high half of reciprocal series by splitting even and odd coefficients, cropping irrelevant convolution intervals, and using fixed evaluation/interpolation. The final bilinear trace uses public coefficients and needs no nonlinear field multiplication if both operand banks are available. Integer Mobius orders frequency groups, but the hybrid's further arithmetic savings come from Frobenius/parity and joint Schur, NOT from claiming a new direct support decoder.

An actual prime-divisor root-order projector experiment, order_projected_radix_phase.js, was also run: forced p=3,5,7,13 gives all 144 exact phases each but mean counts 5789.2083, 5946.2639, 6119.7986, 6571.3333 respectively. The adaptive exact-binomial expected-cost policy picks no such splits on this panel; do not repeat or count these forced routes as a saving.

## Physical admission failure

For simultaneous radix banks the size is B*w+ceil(N/B) field words. At B=8,w=35,N=4095 this is 792 words = 9504 bits, without the rest of the decoder. Even arbitrary real B gives 2sqrt(w*N)>757 words for this layout, so choosing a different radix alone cannot fit 889Q. This is a limitation of the materialized representation, not a universal lower bound. Streaming/adjoint contraction and reversible joint rank/coordinate transformation must be implemented and measured; the CPU schedule cannot be adopted. At 42 CCX per ordinary full-field product, directly mapping 3753 calls would be about 157626 one-way CCX before inverses/undo; that is an illustrative naive mapping, NOT a measured paid value or lower bound.

No new full KMB, no official score, no proof of the physical width or 10k short paid / 285k full mean. No submission, adoption or merge. The full 631-case and forced order projection receipts are provided with runnable Node sources.
