# Direct arithmetic Möbius phase, 2026-12-09 — NOT ADOPTED

Target: newest <=285k 889Q short arm. PR #678 at 7499348fe675556f3fbb858ead17a10021621e69 also records 000523bf, an exact but ~1.4M average-paid full circuit; it is a comparator, not an admissible replacement.

This independent CPU implementation no longer explicitly computes a scalar locator via BM, EEA or continued fractions. It obtains the weighted moment multiplication pencil H0^-1 H1 by rank-2 Cauchy displacement, with fixed chart nodes (not a restriction of error support). The diagonal+rank-one pencil generator still encodes locator-equivalent information; this does not eliminate the underlying nonlinear inverse problem. The new exact rank-conservation certificate proves that lower bounds on child Hankel ranks summing to the parent rank are exact. Arithmetic Mobius inversion separates prime-power order classes; binomial support counts choose the splitting policy with an exact integer expected-cost DP. All four cases per weight 0..35 are synthetic tests, same seed and supports/masks as earlier prototypes.

| File | mean counted field-product calls | error |
|---|---:|---|
| direct_pencil.js | 94018.0694 | support/amplitude/phase 0/144 |
| direct_rank_conservation.js | 33997.8681 | support/amplitude/phase 0/144 |
| direct_cauchy_dp.js | 17640.2917 | support/amplitude/phase 0/144 |
| direct_phase_closure.js | 15751.3125 | phase 0/144 |

The last variant uses the public-mask trace-dual Fourier polynomial C(X), with C(alpha^i)=dual(M_i)/alpha^i. On a CRT coset, fold C using X^m=alpha^(offset*m), then evaluate the weighted functional by baby-step/giant-step bilinear contraction. It has no full support list output, though rank-one leaves still use a root/amplitude calculation and public mask indexing. 456 block closures and 398 singleton closures observed, zero linear closures in this policy's test cases. Weight-35 product counts: 32421, 41123, 30321, 30835. The field-product counts exclude public/fixed linear transformations, field squarings and final trace bilinear terms (separately counted as phaseTerms); they include some unit/zero products, are algorithm-specific CPU counts, and are not physical paid estimates. All versions are noncompetitive; prior BM-based binomial prototype had lower mean counted products (5883.5764), so no new overall arithmetic record is claimed.

Local container startup failed. No full KMB generated or changed, no physical allocation of the matrices and cached blocks, no Native KickMix or Lean verification, no official salts run for this code. 889Q, short-arm ~10000 paid and full ~285000 paid are unverified/unachieved. Normal-path restoration counterexamples remain. No adoption, merge or competition submission. Reproduce each independent script with Node; corresponding JSON receipts included.
