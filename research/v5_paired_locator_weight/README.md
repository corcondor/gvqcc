# Paired physical locator/weight code and ghost-suppressed trace

Research only. Exact GrayTransport v5 complete binary SHA256 53af3b2fc9285a3ffab0deab4f42ad822725f30c175422e0412d69fc8f355b6a. No new full paid saving, no score claim, no submission. #441 is the later full v6.2 reference (not used for this binary extraction). #438/#440 are post-CRT modules, #436 only isolated the locator code and demonstrated ten affine-clean wires. The present work identifies the second, disjoint physical code.

## Actual full-tape extraction

At cut 467988836 the weight wrappers before 4024 ordinary phase tests give 420 independent GF(2) rows on exactly 420 wires, disjoint from #439's 420 locator wires. 135592 cross-ratio comparisons pass with #439's fixed evaluation point assignment. The weight chart has zero affine offsets and degree <=34; locator L has constant 1550. Ordinary and separate batch165 panels, 512 lanes each, are re-executed against the original complete KMB. All five counters zero on these two panels; total paid 161837211 and 161855871, respectively. The remaining 60 wires are not all clean: ten zero and fifty varying at this cut on both panels. They must be preserved until proved dead or lent reversibly.

For independent Padé locator P and numerator N, L=P*G. gcd(L,H)=monic(G) and G divides weight H in all 1024 recovered ordinary/batch cases. The raw root scaling H(r)/e_r is stable: 15827 training instances, 15786 known-coordinate holdout instances agree, 82 new coordinates. The combined observations cover 4094 nonzero field elements. Assuming a vanishing top Fourier coefficient infers the missing value at 1444 as 3272, giving a degree-102 square polynomial with 47 nonzero coefficients (candidate scale only; no all-input theorem).

## New rootless trace architecture

If L=P G, H=G J, P is split squarefree with nonzero roots, and G has no physical roots, the ghost root contributions to the multiplication trace of H F modulo L vanish, including repeated factors. A mask polynomial F evaluated at each physical root can absorb the reciprocal of the fixed weight scale. An equivalent formal Laurent computation uses H L'/L; for k>=deg H, the coefficient at X^k is sum H(r) r^(-k-1). The derivative identity H L'=H P'G+L JG' exhibits the cancellation. No need to compute gcd or enumerate roots in this reference method.

Actual extracted L,H: 128 ordinary + 128 batch lanes, 7943 nonzero root instances. Fixed-constant series recurrence through k=4129 and independent mixed-radix DFT (GF4096) reconstruct the entire weighted support and raw-mask inner product. Zero support, weight and phase mismatches on the 256 lanes. The independent reference uses the true P,N only for checking. This is classical arithmetic reference, not a physical quantum splice. The implementation uses 144550 modeled variable field products per lane before any inverse/restoration, or 6071100 CCX in a naive 42-CCX product realization; reject this realization. No general lower bound. No score improvement and no full replacement claimed. The scale fit includes the two panels, not an independently proven closed form. Dense/zero inherited failures remain unresolved.

## Design gates and literature

- Use the paired chart, not another ordinary root extractor; a fixed-dimension transposed/blocked series or specialized quotient trace must fit the existing phase budget and reversible scratch/liveness constraints before compilation.
- Paterson–Stockmeyer, nonscalar multiplication complexity, DOI 10.1137/0202007; Kedlaya–Umans, modular composition/factorization, DOI 10.1137/08073408X. These motivate blocked/composed evaluations, not claims that their asymptotic bit complexity is a reversible CCX bound.
- Coxon additive FFT and #438 rootless BM/DFT reference; unlike that reference the inputs here are the two actual padded physical polynomials, not a newly computed monic P.
- Verify local algebra in Lean 4.35.0. This is not a proof of the extracted-code premise for every legal input or a whole circuit proof. No submitted circuit modified.
