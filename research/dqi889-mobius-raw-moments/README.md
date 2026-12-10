# Raw-syndrome arithmetic Möbius decoder — CPU research, NOT ADOPTED

The end-to-end follow-up starts with the raw 70 words and public mask, uses a packed Padé reconstruction, and evaluates the adjoint on an in-place cyclic moment register.
The standalone 889Q KMB returns every input and work register in the native panel at 55,353,000 paid per shot.
See the [reversible design](FUSED_PADE_ADJOINT_JA.md), the [native receipt](fused_native_receipt.json),
and the [single-KMB byte manifest](fused_manifest_receipt.json).

The Cartier follow-up adds a raw-syndrome CPU round trip, a standalone 889Q phase tail, and Lean proofs.
See the [design and scope](CARTIER_ABI_NOT_ADOPTED_JA.md), [primary sources](CARTIER_SOURCES_JA.md),
and [verification receipt](cartier_abi_receipt.json).

Parent research: PR #678 at 58e4e46996cfe1ca4dc5060c2bec58241923b5d3. Target is the short arm of 17085402, not the 316k/334k decoder. No parent KMB was downloaded or modified in this experiment. The container was unavailable, so only JavaScript arithmetic could be executed. No KMB, native KickMix, Lean or official result. No merge/adoption/submission.

## Exact construction

Let s_k = sum_i a_i x_i^k, a_i=e_i x_i, with distinct nonzero x_i and w<=35. Input is the official 70 consecutive moments, not a supplied root list. The leading w x w Hankel matrix H has factorization V diag(a) V^T and is invertible. The shift U=H1 H^-1 is V diag(x) V^-1. Our compact coordinate implementation obtains its recurrence from raw moments; this is equivalent information to an annihilator and still costs too much. It is NOT the old complete decoder.

For q in {13,9,7,5}, h=X^(4095/q) in the quotient algebra, zeta=alpha^(4095/q), define E_t=sum_{j=0}^{q-1} zeta^(-tj)h^j. Characteristic 2 and odd q imply 1/q=1. E_t(x_i) is exactly the indicator of exponent j_i=t mod q. For q=p^a let B_b=sum_{t: q|t*p^b} E_t. J_b=sum_{c|p^b} mu(p^b/c) B_(log_p(c)) isolates exact order p^b. All calculations are in the quotient algebra. Recursive CRT partitions exhaust every root. For rank 1 the projected sequence directly gives x=s1/s0 and e=s0/x; for general rank the numerator P and derivative F' are passed through factor remainders and e=P(x)/(xF'(x)).

The rank-policy variant computes the actual integer weights binom(groupCapacity,k)*binom(capacity-groupCapacity,d-k) and chooses an initial rank by a fixed expected-cost model. Incorrect rank guesses are rejected by exact F | E*Q_candidate (not probabilistic acceptance); retry doubling until a certified factor is found. The partial sequence E/F has nonzero weights 1/F'(x_i) on the projected roots. If a monic degree<=k candidate from 2k moments annihilates the projector, it must equal the minimal factor by moment uniqueness. Frobenius squaring orbits of exponent j -> 2j mod q generate all nonzero powers for q=13 and 5 (orders 12 and 4), and two orbits for q=9 and 7; reduction modulo variable F is NOT free.

## CPU verification

All four algorithms run the same 144 synthetic raw-moment cases (weights 0..35, each uniform, fixed residue class mod13, primitive exponent, and outside first33 positions). Each exactly reconstructs support, amplitudes and all70 moments and agrees with independent mask parity, 0 observed mismatches. These are not official seeds and not 576 distinct cases.

| implementation | mean modeled multiplication calls | max calls | error |
| --- | ---: | ---: | ---: |
| decoder.js (direct projected moments) | 6524.125 | 17722 | 0/144 |
| joint_residue.js (gcd and weighted residues) | 5983.0556 | 16006 | 0/144 |
| certified_occupancy.js (idempotent rank certificate) | 5915.4514 | 15187 | 0/144 |
| binomial_occupancy.js | 5883.5764 | 15361 | 0/144 |

The model counts actual field-product calls in its variable polynomial operations, including pointwise evaluation/interpolation and possible zero/one operands. Fixed scalar linear maps and squaring are separately free in this model, NOT a physical resource proof. CPU branching, storage, inverse operations, coherent control, and uncomputation are not a KMB. Weight35 binomial variant: 14271,15361,13097,13330 products, 137..153 inversions. Initial raw recurrence alone costs 2521 product calls and 35 inversions in those four cases. No evidence for 10k paid or 889Q compatibility; not an improvement of the current whole circuit. Stage attribution in the earlier prototype can include recursive work; use total counts, or the binomial variant's stage breakdown.

## Obstruction to a free linear subgroup extraction

For even a single unknown root x and arbitrary nonzero e, a fixed GF(4096)-linear map from s0..s69 to the subgroup moment e*x*1[x^d=1] would require a degree<=70 polynomial agreeing on all 4095 nonzero x with x*sum_{j=0}^{4095/d-1}x^(dj). For any proper divisor d this is impossible modulo X^4095-1 (the latter has nonzero monomials of exponents >70). GF(2)-linear maps also fail: express each field-word linear map as a linearized polynomial in e; comparing coefficients of e for all field values gives the same obstruction. This is NOT a general gate lower bound. A genuinely nonlinear initial coordinate transform is still needed. Do not assume the above recurrence is the final desired direct integer-theoretic decoder.

Reproduce: node decoder.js; node joint_residue.js; node certified_occupancy.js; node binomial_occupancy.js. JSON receipts beside each script.

## Reversible residue phase and 900Q integration

The Laurent-quotient circuit reads the mask via a scalar Wronskian and restores
the raw 70 syndromes. The 900Q splice feeds a residual public mask to the pinned
5a485088 KMB and applies the syndrome-linear term at its entrance. See the
[equations, cost, and Native receipts](DIRECT_RESIDUE_FUSION_JA.md).

The pinned six-plane count ABI has an exact shared-prefix decoder. An
integrated quartic component uses its multiplicity guard and evaluates an
arbitrary mask from eight weighted moments of the selected class. See the
[norm-class circuits and comparisons](NORM_CLASS_REDUCTION_JA.md).

The `091097cf` portfolio DQI tape also has an experimental connection that
partitions the public mask, derives one norm class's weighted local moments
inside the KMB, and restores the original interface. See the
[full-image connection](NORM_CHART_CONNECTION_JA.md).

A syndrome-linear lift now performs the norm-class mask split without
recomputing the rational function. See the
[full KMB, cost, and official verifier results](NORM_DUAL_MASK_JA.md).
