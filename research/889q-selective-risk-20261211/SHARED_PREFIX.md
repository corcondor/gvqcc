# Shared 69-prefix projective state — CPU evidence only

This is a specialization of the existing BM algorithm and #678 two-step projective continuation, not a novel recurrence algorithm. Unlike the dense reference, it directly exposes the two shifted minors through state already maintained by BM.

After 69 moments, legal weight w<=35 implies BM complexity exactly w. For w<=34 the first 69 moments already determine the locator and the last discrepancy vanishes. For w=35, no polynomial degree <=34 can satisfy the first 69 moments: it would have at least 35 consecutive vanishing evaluations of the moment recurrence, forcing it to vanish on all 35 distinct nonzero roots by Vandermonde. A legal degree35 exists. Let C,B,k,p be projective BM state after processing indices 0..68, B the row saved at the last degree update, k its shift to index 69 and p its discrepancy at that update. Put A=z^k B. Reverse both rows in length 36 to obtain the rectangular Hankel nullspace vector A_rev (degree<=34) and provisional degree35 row C_rev. They satisfy all 34 recurrence rows, and the final discrepancy of A is exactly p, since disc(z^k B,69)=disc(B,69-k)=p. Hence the last update is P*=p*C + d*z^k*B where d=disc(C,69). No division, no second inverse or Hankel solve; the existing pivot provides one of the two boundary residuals. If d=0 no update is needed. The H0 singularity is k!=1 (A_rev coefficient 34 zero); H1 singularity is deg(z^k B)<35 (A_rev coefficient 0 zero). These classifiers need not be emitted if the common update is used. For physical integration the history shift and second row must be available coherently; ordinary BM variable-length branching is not a KMB schedule. Both numerator and denominator can share the projective update; a homogeneous rational ratio does not require normalizing the locator solely for phase. The 69-prefix state is NOT established as a live ABI of 61c77130.

Actual independent JS execution:
```json
{
  "seed": "0x26121269",
  "cases": 6016,
  "locator_errors": 0,
  "modes": {
    "all": {
      "cases": 2304,
      "errors": 0,
      "H0_singular": 0,
      "H1_singular": 0,
      "both_singular": 0,
      "nonzero_final_updates": 64,
      "mean_boundary_field_products": 20.436197916666668,
      "max_boundary_field_products": 107
    },
    "w35": {
      "cases": 2048,
      "errors": 0,
      "H0_singular": 0,
      "H1_singular": 0,
      "both_singular": 0,
      "nonzero_final_updates": 2048,
      "mean_boundary_field_products": 106.96044921875,
      "max_boundary_field_products": 107
    },
    "h0": {
      "cases": 512,
      "errors": 0,
      "H0_singular": 512,
      "H1_singular": 0,
      "both_singular": 0,
      "nonzero_final_updates": 512,
      "mean_boundary_field_products": 105.96875,
      "max_boundary_field_products": 106
    },
    "h1": {
      "cases": 512,
      "errors": 0,
      "H0_singular": 0,
      "H1_singular": 512,
      "both_singular": 0,
      "nonzero_final_updates": 512,
      "mean_boundary_field_products": 105.986328125,
      "max_boundary_field_products": 106
    },
    "both": {
      "cases": 512,
      "errors": 0,
      "H0_singular": 512,
      "H1_singular": 512,
      "both_singular": 512,
      "nonzero_final_updates": 512,
      "mean_boundary_field_products": 104.9765625,
      "max_boundary_field_products": 105
    },
    "zero34": {
      "cases": 128,
      "errors": 0,
      "H0_singular": 128,
      "H1_singular": 0,
      "both_singular": 0,
      "nonzero_final_updates": 128,
      "mean_boundary_field_products": 72.9765625,
      "max_boundary_field_products": 73
    }
  },
  "boundary_cost_definition": "nonzero field products in last discrepancy and projective update; excludes prefix, normalization, phase and uncomputation"
}
```
Counts are field multiplications for final discrepancy and correction only, not paid. The entire prefix, reversible control/return, actual phase, native and official are not included. The original short route remains unrepaired. No new full KMB, Lean run, adoption, merge or submission. The dense oracle in SHARED_NULLSPACE.md and prior #678 provide independent cross-checks; #303 and #300 contain existing packed Euclid components, #308 and febf5c68 contain shared-phase work.
