# C45 Bank 5 — coupled dual and dynamic phase flag (research only)

Parent: 34c7abab7ef880f66cab0c5e9cca7fa3d9525b89. Official verified baseline: 86c0abc609312096758b111f88ef4341ef098e4c (#639), 3202 paid/pass; Bank 5 234 paid. **No adoption, submission, or main update.**

## Cover synthesis
For E=F2^30 tensor F2^7 and a low two-plane U=<u,v>, compute K_U(A)={s: a.(s tensor u)=a.(s tensor v)=0 for every a in A}. The span of allowed planes is P(A)=sum_U K_U(A) tensor U. Update fibers by two linear constraints per annihilator, retaining actual paired-plane rank as feedback. On two- and three-dual searches, respectively start from dimensions 199 and 202, introduce 7 and 10 annihilators, and retain rank 192 with 96 independent paired planes. This is a constructive heuristic, not a global optimality proof.

Fixed previous cover: 1131 planes, 4222 single exchanges; none increases the immediately executable products at the old stopping point. Quotient hashing of supports of <=3 planes found only the existing nonzero direction. Two-dual realization releases rank 1 and 2 after its first 3 and 6 products; three-dual realization releases rank 1, 2, 3 after its first 3, 6, 9 products.

## Physical synthesis results
| dual count | width | paid | HMR | instructions |
|---|---:|---:|---:|---:|
| 2 | 181 | 231 | 135 | see archive |
| 2 | 128 | 310 | 214 | see archive |
| 2 | 128 | 301 | 205 | see archive |
| 2 | 128 | 298 | 202 | 74624 |
| 3 | 181 | 231 | 135 | see archive |
| 3 | 128 | 299 | 203 | 74481 |

All four complete 128Q KMBs independently executed on all 1219 legal addresses in both directions: zero output, address, workspace and HMR phase coefficient mismatches. The 181Q circuits violate the width cap. The 298-paid 128Q circuit is 64 paid worse than the official Bank 5 and is NOT a replacement candidate.

298 paid = 96 mixed + 4 low + 131 independent high + 54 high recomputations + 13 final cleanup flag regeneration. Dynamic phase flag: if L is retained function space, Q(K)=span(K plus all pairwise products of K), require L subset Q(K) before erasing discarded directions, with measurement-conditioned quadratic correction. Construct nested reversible flags from F; terminal 27-dimensional flag requires 13 paid to regenerate instead of fixed 30-dimensional/16-paid flag. Three dual directions cost one more recomputation than two, so dual count alone is not an adequate objective.

## Provenance and limitations
91,425 angle words uint8 row-major SHA256 a32fbcf4b355a12c3cacec209c0b1518096fde07651b24366b3e2040b9bb79a4 matches the official baseline recovered_words_sha256 exactly. Complete exact coefficient NPZ not recovered. Lean 4.35.0, KickMix 1.0.0 and official evaluation not run; no full-bank submission. Research archive (separately provided, not committed as binary here): GVQCC_C45_CoupledDual_128Q_RESEARCH.zip, SHA256 50a81e8e874ebef2c92ce548232dca6246e110dd2d394efb14238e874c47d130. Contains source, paired-cover certificates, generation traces, KMB binaries, standalone audits, reproduction README.

Next objective: joint temporal generation/consumption/cleanup synthesis minimizing paid directly, not maximizing dual count; preserve 128Q and target fewer than 3 additional paid over the 231-paid unconstrained construction to beat the verified Bank 5.
