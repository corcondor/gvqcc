# Shared rectangular Hankel boundary — CPU reference only, NOT ADOPTED

Parent research commit 239c92347299a5fc270383a253d7c5d6023ae86b; archived parent KMB SHA 61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85 (not recovered here). Prior #232, #334, #338, #339, #303, #308 and #678 must be reused. #678 already has fused two-step BM completion; do not present this as the first rank-35 solution.

For S_j=sum a_i x_i^j, set R_ij=S_(i+j+1), 0<=i<34, 0<=j<35. H0 and H1 are the first/last 34 columns of R. With distinct nonzero roots and amplitudes, rank R=min(34,w); for w=35 this follows from V34 diag(a*x) V35^T. A nonzero kernel polynomial A (degree<=34), unique projectively for rank 34, satisfies det H0=0 iff A34=0 and det H1=0 iff A0=0. In rank 35 of the square H35, the boundary functional rho(A)=sum A_j S_(j+35) is nonzero. Find B monic degree35 satisfying the same first 34 recurrence rows, by adjoining the column S_(i+36). Set P*=rho(A) B + rho(B) A in characteristic two. This is a nonzero homogeneous true locator of degree35, even when both shifted charts are singular. For w<=34, first free-column null vector A is the true monic locator, and both residuals vanish. No probabilistic fallback is mathematically necessary for this reference. Dense row reduction is a validation oracle, not an implementation suitable for 889Q. A physical realization should reuse an already-live projective approximant basis (compare #678) instead of allocating the matrix. Do not claim the basis exists at the physical seam or that the shortest route is repaired. Phase test uses Forney/root enumeration only for the independent CPU reference, not as the proposed quantum decoder. Product counts count nonzero field multiplications only, not paid, and exclude input generation and phase test. No Native, Lean or fresh official evaluation. No adoption, merge, submission.

Actual JS execution (independent synthetic inputs, deterministic seed; the mode named natural in code is alternating weights 34 and 35, NOT official natural distribution):

```json
{
  "seed": "0x26121235",
  "field": "GF(4096), 0x1053",
  "modes": {
    "balanced": {
      "cases": 2304,
      "H0_singular_weight35": 0,
      "H1_singular_weight35": 0,
      "both_singular_weight35": 0,
      "locator_errors": 0,
      "phase_cases": 24,
      "phase_errors": 0,
      "mean_nonzero_field_products": 14725.548177083334,
      "mean_BM_nonzero_field_products": 1760.73828125
    },
    "natural": {
      "cases": 2048,
      "H0_singular_weight35": 0,
      "H1_singular_weight35": 0,
      "both_singular_weight35": 0,
      "locator_errors": 0,
      "phase_cases": 24,
      "phase_errors": 0,
      "mean_nonzero_field_products": 22671.9833984375,
      "mean_BM_nonzero_field_products": 3779.21240234375
    },
    "H0": {
      "cases": 512,
      "H0_singular_weight35": 512,
      "H1_singular_weight35": 0,
      "both_singular_weight35": 0,
      "locator_errors": 0,
      "phase_cases": 24,
      "phase_errors": 0,
      "mean_nonzero_field_products": 22670.923828125,
      "mean_BM_nonzero_field_products": 3780.755859375
    },
    "H1": {
      "cases": 512,
      "H0_singular_weight35": 0,
      "H1_singular_weight35": 512,
      "both_singular_weight35": 0,
      "locator_errors": 0,
      "phase_cases": 24,
      "phase_errors": 0,
      "mean_nonzero_field_products": 22705.2421875,
      "mean_BM_nonzero_field_products": 3847.5
    },
    "both": {
      "cases": 512,
      "H0_singular_weight35": 512,
      "H1_singular_weight35": 512,
      "both_singular_weight35": 512,
      "locator_errors": 0,
      "phase_cases": 24,
      "phase_errors": 0,
      "mean_nonzero_field_products": 22667.236328125,
      "mean_BM_nonzero_field_products": 3776.39453125
    },
    "first34zero": {
      "cases": 128,
      "H0_singular_weight35": 128,
      "H1_singular_weight35": 0,
      "both_singular_weight35": 0,
      "locator_errors": 0,
      "phase_cases": 24,
      "phase_errors": 0,
      "mean_nonzero_field_products": 7837.3046875,
      "mean_BM_nonzero_field_products": 1369.1640625
    }
  },
  "failures": 0,
  "phase_cases": 144,
  "rank35_products": 60547381,
  "rank35_bm_products": 10203604,
  "rank35_cases": 2752,
  "total_cases": 6016,
  "rank35_mean_products": 22001.22856104651,
  "rank35_mean_BM_products": 3707.704941860465
}
```
