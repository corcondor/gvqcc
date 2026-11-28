# Toeplitz-56 systematic randomized guard (research only)

Physical PR350 parent SHA256: 0b421aa761f33ba58482039b09a5491d62e11a70d930d58e2d8a0bff2042d483. Exact prefix retained to op 482965625. Candidate raw SHA256 1c1ce0691c35f9f1cd75de6d68065d35b3e14861af583613e6a79007c1b8615f; compressed SHA256 e141cce1388f31acef9c0a02ba9ecd42dab447b40db39912e82e93da7be870ef.

900Q, 797425 classical bits, 483056345 ops, 318048 static paid. Guard 778 -> 54 paid. Prefix unchanged. Uses 839 fresh independent HMR outcomes on a clean scratch line, not a seed fixed from a verification panel. The 56x784 Toeplitz shear is undone exactly; scratch AND-chain is returned by HMR and conditional CZ. Zero guard is exact on zero, with false positives at most 2^-56 for each fixed nonzero 840-bit syndrome under the ideal independent measurement model. Proof: if b=0 in s=(a,b) then no false positive; otherwise the first nonzero b_j0 gives distinct causal pivots r_(i-j0+783), each row depending only on its pivot and earlier seed bits. Conditional on all nonpivot seed bits, this is a triangular bijection. No promise about existing structural DQI errors or dirty-scratch states.

Independent full-tape bit-parallel replay, same inputs as #350:
- zero144: union 0, total paid 40461749
- dense144: 68 restoration, 36 phase, 0 ancilla, 0 mask, union 68, paid 45522196
- ordinary512: all zero errors, paid 161851907, mean 316117.005859375
- batch165/512: all zero errors, paid 161870038
KickMix 1.0.0: complete prefix partitioned into native chunks plus new suffix, shared simulator; 16 zero, 8 ordinary, 8 batch165 (incl lane381), no observed error in any category, paid 10118992. No claim of 102400 full official validation.

Compared with #350, -724 static paid and -282.1875 ordinary mean paid. Compared with the adopted Gray128 reciprocal (317994 static, matched ordinary mean 316089.162109375), +54 static and +27.84375 mean. Not an acceptable replacement under the no-paid-increase constraint, not submitted. No new official score.

Cross-task same-control direct fusion scan: DQI 437614889 ops, all 15 chemistry loaders, InvSqrt 27362 ops, no accepted pair. Affine-adjoint scan: chemistry and InvSqrt no hit; DQI timed out. Chemistry phase quadratic quotient on legal addresses yielded no replacement; fixed-word refit with stricter margins gave worse lambda_eff. No claimed new chemistry/InvSqrt cost reduction. Sources and compressed circuit supplied separately.
