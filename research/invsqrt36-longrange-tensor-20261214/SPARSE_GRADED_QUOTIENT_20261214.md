# Sparse and temporally localized graded quotient — 2026-12-14 JST

Research only. Parent SHA256 be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d, 36Q, 33 rotations, 1420.5 expected paid. Original circuit author Syed Asad Ali. No accepted new KMB or paid/official score improvement.

## Sparse quotient basis
From the 166 independent minimum-completion-degree-20 product functions, use their 27-bit degree-19 dual obstruction signatures. Enumerate all 1-, 2-, 3-term signatures and join collisions. All nonzero coefficient relations of weight <=6: weight4=1, weight5=14, weight6=181, total196. Rank139. Minimum-total-support basis comprises one weight4, 13 weight5 and 125 weight6 vectors: 819 terms. This is exact global minimum of total coefficient support for a kernel basis, not physical gate count. Unique 4-term example p10137+p15534+p16673+p18418 has degree19, span8281, 1460027 ones. All 139 basis rows independently recomputed from parent KMB on all 3133452 legal inputs and all formal HMR histories; each has minimum completion degree19.

## Temporal contraction
For each time cut, prefix/suffix obstruction spaces have intersection dimension r_t. Every kernel basis must have at least r_t crossing relations. Latest-first elimination constructs 139 basis vectors attaining equality at every cut; exact minimum total time-span 258496 instructions, max span4107, total weight2124. Minimum-weight basis: total span1031906, weight819. Local join of 5839843 signatures with up to four terms and span <=4107: 127191 collision pairs, 1835 distinct relations (weight5=2,6=8,7=152,8=1673). Pool of 2101 relations used for matroid greedy weighted support+lambda*span. lambda=.002: span397422, weight1156. lambda=.05: span258677, weight2097. Mixed optimum only within enumerated pool. Neither temporal span nor coefficient support equals physical width/paid.

## Direct canonical degree calculation
D={1,...,N}, N=3133452. For mask m<=N every submask is <=N; monomials m>N vanish on D. Thus once f(0) is chosen, coefficients for m<=N are uniquely determined by the subset Mobius transform. The only degree-21 legal mask is 2^21-1. Choose f(0) to cancel this coefficient; set all m>N coefficients zero. This defines a linear section of the evaluation quotient minimizing degree for every function. Direct transform of all 194 functions from the parent rechecked previous shortened-RM results. Exact graded dimensions of the 189-dimensional full span:
20:27; 19:140; 18:0; 17:1; 16:1; 15:2; 14:1; 13:2; 12:1; 11:2; 10:1; 9:2; 8:1; 7:2; 6:1; 5:2; 4:1; 3:2. Hence 189=27+140+22. In the 166-dimensional high-only span there is no nonzero degree<=18 combination, including after adding the three degree-19 functions (obstruction rank166+1). Do not pursue further degree reduction of those 139 directions by XOR alone.

## Explicit new identities
p7213+p8128: min degree11 (each initially19). p8128+p19793: min degree17, support783. Further exact identities checked directly on all legal x and all formal histories:
- p7213+p8128+p8162 = [2^18 <= x < 2^20] (degree3, span949, support786432).
- p6350+p6523+p7213+p7955+p19793 = 1+[2^16 <= x < 2^18] (degree5, span13443, support2936844).
Here + denotes XOR; p_t is product of the actual controls of parent CCX at zero-based native instruction t. These are original-circuit functional equalities, not replacement-circuit proofs.

## Physical connectivity
2101 relations and versions omitting one term compared with 455632 actual single-wire / physical quadratic features across stable cuts on 8695 inputs; no direct matches. General affine combinations and new synthesis not excluded. Uncapped suffix quadratic bank: 1792 input samples, 14978 extracted cuts, 67 eligible CCZ, 116367 features, 63 sampled hits (including saturated bank). Only 7-term hit at 20417 exact-tested: 7936 failing legal inputs. Other 62 dense hits not full-domain tested. Expanded branch-dependent data/actual measurement guard phase quotient for 20417: 4863 inputs, 134 cuts, 15694 features, rank5478, 25 history monomials, no solution, including separate tests restricted to each value of b2412. Seven data-only windows have sampled output quotient rank smaller than paid count; actual synthesis not completed. No new KMB, official verifier, or score claim.

## Reproducibility
Conversation artifact invsqrt36_sparse_graded_quotient_20261214.zip, 33 members, 395625 bytes, SHA256 5a12cc49dc4d9e5a0462a6a591db7cc3512a4b20d5c3a4c71fc1c1cea1f198c9. ZIP contains scripts basis_search.py, short_relations.cpp, pareto.py, canonical.py, verify_factored.py, local_anchor.py, temporal_phase.py, verify_phase.py, branch_phase_quotient.py, partial_phase.py, inspect_windows.py, all raw receipts and dependencies, checksums. Restore parent KMB in longrange_tmp from pinned prior commit c930779911f196d8fd197e5cd74521f21a7cc265. ZIP itself not transferred to GitHub; this is summary with explicit scope.
