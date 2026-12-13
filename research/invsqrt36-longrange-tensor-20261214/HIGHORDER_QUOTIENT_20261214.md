# Higher-order invariant closure and degree quotient (2026-12-14 JST)

Research only; **no accepted KMB, paid reduction, new official validation or submission**. Parent SHA256 be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d, 36Q / 1420.5 paid. Original circuit author: Syed Asad Ali.

## Exact high-degree invariant algebra

From 1,425 prior verified long-distance identities re-extract the 200 target CCX product functions p_t on all 3,133,452 legal inputs and all formal HMR histories using packed decision DAGs. All 200 are history independent. There are 194 distinct nonconstant functions, GF(2) span rank 189. Exact global XOR kernel basis:
- p6350 + p6523 + p7590 = 0
- p6351 + p6523 + p7594 = 0
- p6351 + p6523 + p8162 + p19788 = 0
- p6351 + p6523 + p7840 + p8162 + p20150 = 0
- p6350 + p6351 + p20152 = 0

15,331 pairs separated by >=1024 instructions: 195 zero products, 17 absorptions, 257 nontrivial pair-product equalities (223 classes). 24 selected generators' complete order 2–4 products yield five four-to-three factor reductions. Example p6303*p10653*p13999*p14650 = p6303*p13999*p14650, span 8347.

Adaptive orders 3–8: 13,012 antecedent candidates, exact minimal implications by order 206,1688,2567,2969,0,0 (total 7430), minimal zero products 14,12,19,36,0,0 (total 81). Minimal means removing any one antecedent factor invalidates the implication; counts are not linearly independent and are not exhaustive over all combinations. Selected 7/8-factor search found no further minimal implications. On 22 selectors, complete restricted conditional multiplication kernels sum to 690 basis directions (per-selector independence, not global independence).

Let S=p6346*p10061*p13803*p16181*p17265*p18914. S has 144 supporting legal inputs. Exact S*p15839=S and S*(p10186+p10301+p19310)=0. Span of latter 12964 instructions. Restricted 194 columns -> 153 distinct nonzero columns -> rank 121, kernel dimension 32.

Sparse difference: p6346+p13055 = [x=2], distance 6709. p6350+p7590 = p6351+p7594 = [1<=x<=63]. Never discard rare legal inputs.

## Exact punctured Reed–Muller degree quotient

For legal D=[1,3133452] in 22 bits, evaluate degree<=d polynomials. Its dual is the shortening to D of RM(21-d,22), i.e. low-degree dual polynomials vanishing on illegal x. Partition illegal points into aligned Boolean cubes and solve their restricted ANF zero equations. Superset zeta transform yields exact pairings with every p_t. Dual dims for d=20,19,18,17: 0,27,337,2455. Obstruction rank on the 189-dimensional function span: 0,27,167,167; dimensions of degree<=d subspace: 189,162,22,22. Thus exact minimum completion degrees: 166 functions at 20, 3 at 19, 25 at <=17. (On the specific legal 20-variable cube alone: 87 degree20 and 70 degree19.)

All 166 degree-20 generators independent. The top-degree obstruction map has rank 27, kernel dimension 139; **139 independent directions can be changed to degree <=19**, no nonzero combination has degree <=18 in this subspace. Found 14 five-term examples, not exhaustive. E.g. p9643+p16741+p17068+p17691+p19245 has minimum completion degree exactly19, spans 9602 instructions and is nonzero on 1545266 legal inputs. The quotient compression is not an AND-count or paid bound.

## Physical search and limitations

161 unconditional data-only windows: 11039 candidates, including 10525 simultaneous multi-omissions. Three sample hits rejected on all-domain replay (3072,3072,1024 errors). 13 conditional correction blocks: 79 candidates, 77 data/classical matches, zero same-guard quadratic phase-repair hits. Four suffix controlled-permutation groups: exact care 42,42,142,142 rows, all affine selectors and 1–2 rank-one transvections, no hit. General 3–5 paid resynthesis for six-paid blocks not performed. No new accepted circuit.

Reproducibility archive `invsqrt36_highorder_quotient_20261214.zip`: 376253 bytes, SHA256 6c33dfaed15248a858ab4e93e1f3e1530534433522d2d7fd5fa92723d94500dd, 36 entries, ZIP integrity checked. Full scripts and receipts are in the conversation artifact; archive itself has not been uploaded to GitHub. Reuse exact parent from prior pinned commit, not a different tape.
