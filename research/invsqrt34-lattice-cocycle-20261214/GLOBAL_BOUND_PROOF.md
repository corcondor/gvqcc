# Arithmetic-independent width/cost lower bounds (2026-12-14 JST)

Scope: KickMix basis-state/phase-tracking gate model, every legal input and every measurement history. NOT a new KMB, submission, or proof that 36Q is optimal. No assumption of a particular arithmetic algorithm. Comparator: pinned 36Q CSA5 default 59860.05218781934, notebook 59860.00639897168, rounded up to 59861. This is a verified older comparator, not a claim about the newest incumbent or an exact expected cost.

## Theorem: R >= 24

Fix a measurement history. Non-generic phases vanish modulo L=1/8 turn; generic rotations give subset sums of R fixed angles. Suppose R<=23, pad to 23 with zeros. Target intervals for x=65..3133452 are disjoint; the tail x=1036300..3133452 occupies a single arc of length delta=1/2300 and contains 2^21+1 distinct codewords, more than a quarter of the 23-cube. The target centers on the circle have maximum gap g<1/600; per-point error including rounding is <tau=2^-24. If all subset sums lie in k arcs of width W, the circle must satisfy L<=k(W+2tau+g), since the complement has at most k target-free gaps.

Complement coordinates to put angles in [0,L/2]. Call angles >delta long. Two long angles differing by >delta have four pairwise delta-separated subset sums (the sum's distance from L is at least the difference). Each 2-face would then contribute at most one codeword to the tail, contradiction. Thus all long angles lie within delta/2 of a common center alpha. Let m be their number.

- m<=9: all sums lie in at most m+1 arcs of width W=(23-m/2)delta. Exact maximum of (m+1)(W+2tau+g)=140510909/1447034880 <1/8.
- m>=10: choose ten long coordinates. Some 10-face contains at least 257 selected codewords. Among Hamming-weight layers separated by >=5, the maximum possible total size is 254, by enumerating all 2048 subsets of the eleven layers. Hence some pair has weight difference k=1..4. Their phase difference has circular norm <=delta; the deviation from k alpha is <=5delta. Therefore alpha is within 6delta/k of jL/k for an integer j. All sums lie in at most k arcs of width W=(23-m/2)delta+6m delta/k. Exact maximum of k(W+2tau+g)=13631563/157286400 <1/8.

Both cases contradict coverage. Thus R>=24 for each valid history. No proof that 24 is achievable.

## Independent Walsh bound

After P data nonlinear gates (CCX/CSWAP), all data bits have the form affine(x) XOR h(Ux), with at most 2P common linear forms in U: induction adjoins the affine parts of the two factors at each product. Every rotation control has nonconstant Walsh support <=4^P. On x=0..2^21-1, treat x=0 as an unspecified common shift of the nonzero Walsh sums. Exact target and tolerance FWHT on uint64 (then modulo 2^61), with one rounding tick per point, yields E=3182919780924121, at most 69331 of 2097151 nonzero-frequency residues in an arc of length 2E. Therefore R*4^P>=2027820. Combining with R>=24 yields P+R>=33.

## Width invariant

Let r_t=dim_F2 span(1,q_1(t),...,q_Q(t))-1 on the legal domain. For each fixed history, data must stay injective since final input is restored; therefore 22<=r_t<=Q. Free affine operations preserve r. A data nonlinear gate changes r by at most one; a reset reduces it by at most one. Let U,D count rank-increasing/decreasing nonlinear gates, H count rank-decreasing resets. Since initial and final r=22, U-D-H=0, hence P>=H+2D. Over any interval I, H_I+D_I-U_I<=Q-22, so H_I<=P_I+Q-22. Thus 22Q forbids resets altogether; zero-paid intervals in 34Q can contain at most 12 independent rank drops, in 36Q at most 14. These are universal necessary constraints but do not bound H,D from the target strongly enough to resolve 34Q or 36Q.

## Numeric certificate

Run `python certify_global_bound.py` (numpy). The equivalent computation was executed locally, with integer/rational inequalities and float display only. All 3,133,452 input targets generated; tail span 0.00041740775267894837 turns, max center gap 0.0015301873962999838 turns, both bounds verified. Exact log2(1/eps)>=37.722 from the verifier's maximum margin 621138291 ticks at x=N and pi<22/7. Per rotation Toffoli-equivalent >=20644/3125. Combining P+R>=33 and R>=24 yields total equivalent lower bound 523581/3125=167.54592. Q>=358 consequently exceeds comparator 59861. At Q=34 the bound is only 5696.56128 versus 59861; at Q=36 it is only 6031.65312. This is not a competitive tight lower bound. No extrapolation, fit, or optimal-width assertion is justified. No merge or submission.

Verifier: https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt36-encoded-regions-20261213/next/base/verify_submission_invsqrt.py
Comparator receipt: https://github.com/corcondor/gvqcc/blob/3f13cfdcf6302e00a8bbf96069c747cbcdfede7f/research/invsqrt36-csa5-merged-20261212/default64.json
