# Verification map for referees

This is a pre-submission research package. It distinguishes three notions of verification: a mathematical argument in the manuscript, a theorem accepted by Lean's kernel, and finite computations used as cross-checks. **A matching finite table is not by itself a proof of a graph-counting algorithm.**

## 1. Correspondence with the original statements

The references are to the [2019 journal paper, pp. 625–639](https://doi.org/10.26493/1855-3974.1605.43f), not just the earlier preprint. Dimension in §3 is real matrix rank. Cycles are simple, undirected and counted once. Switching isomorphism includes vertex permutations. The second conjecture is in the journal version §5.5. The eight-vertex example there is credited to Gary Greaves; existence at that order is not a new claim here.

| In `paper/vectors.tex` | Formal status | Source / endpoint |
|---|---|---|
| Theorem 1, coordinate extraction | Proved, for finite families of distinct nonempty edge sets, including the empty family | [Dimension](lean/NCV/Dimension.lean), `NCV.Dimension.extract_coordinate`, `span_negativeVector` |
| Theorem 1, simple graph specialization | Proved using edge sets of mathlib `Walk.IsCycle`, signings on actual edges, real span and affine span | `mem_cycle_lengths`, `character_walkEdges`, `graph_finrank`, `graph_affine_finrank` |
| Lemma 3, inclusion–exclusion | Proved, before evaluating the number of extensions of a selected set of edges | [Expansion](lean/NCV/Expansion.lean), `negative_count`; [Transfer](lean/NCV/Transfer.lean), `subset_formula` |
| Grouping by a sufficient profile | Proved conditionally on factorization of the extension weight and equality of histograms | `NCV.Transfer.profile_transfer` |
| Finite subset tables; coefficients at orders 8–11; padded trees | Exact kernel computations and equality of the **executable transform** for all orders 12 and up | [Certificates](lean/NCV/Certificates.lean), `vector8` through `vector11`, `profileA`, `profileB`, `treeExpansion` |
| Switching nonisomorphism for every order | Proved over `Fin n` against all permutations and assignments of vertex signs, independently of the transform | [TreeSeparation](lean/NCV/TreeSeparation.lean), `not_switching_equivalent`; [Witnesses](lean/NCV/Witnesses.lean), `small`, `chosen`, `all_orders` |
| Theorem 2, graph conclusion | **Paper proof. Lean reduction with an unproved premise, not a closed Lean proof.** | [Reduction](lean/NCV/Reduction.lean), `Collision`, `BlockCount`, `collision_of_blockCount` |
| Larger fiber bound, Theorem 4 and the Hamilton paper | Paper proofs only, with finite checks | [verify.py](verify.py), [checks.json](checks.json) |

`NCV.Reduction.on_edge` connects the negative lists to signings of the actual complete graph. `BlockCount n` is a **definition of a proposition** about the two selected lists at order `n`. To close the reduction one must show that the extension sum for the actual cycle family equals the list entry produced by the executable transform. Specifically one needs (i) correctness of the endpoint/interior recursion as a counter of paths and lone cycles, (ii) the block-contraction bijection of Lemma 3, including one and two units, and (iii) matching the coefficient arithmetic and indices. The proof of `collision_of_blockCount` takes that proposition as an explicit argument. No axiom implements it. The absence of a `sorry` is not evidence that this premise is proved.

The Lean proof of separation for the trees uses a different invariant from the paper. A vertex of degree one in the source and another vertex on the opposite side of a nonconstant switch would have to cover all vertices by their four negative neighborhoods before and after switching. Their degrees sum to at most 10. For ordinary isomorphism, the sum of the degrees of the neighbors of vertex 1 of A is 8; it is at most 7 everywhere in B. Both lists are interpreted as having no additional negative edges when padded.

## 2. Reproduce

Use Lean **4.19.0** via elan, with mathlib pinned by [lake-manifest.json](lean/lake-manifest.json) to `c44e0c8ee63ca166450922a373c7409c5d26b00b`. Install GNU Make, Python 3.10+ and a TeX distribution with pdfLaTeX, Latin Modern, AMS, geometry, booktabs, fancyhdr, microtype, hyperref and TikZ. On Ubuntu the TeX packages used here were `texlive-latex-recommended texlive-fonts-recommended lmodern texlive-pictures`. From the repository root:

```sh
cd research/fiber-rectangle/v4
(cd lean && lake exe cache get)  # first run; downloads pinned dependencies
make check
```

`make pdf`, `make lean` and `make check-data` run independently. The TeX sources share `paper/layout.tex`. `make lean` builds the local library, invokes `lean/Audit.lean`, and compares its output to [lean-audit.txt](lean-audit.txt). The expected axiom report contains only the standard `propext`, `Classical.choice`, `Quot.sound` or subsets thereof. The closed finite computations use `decide +kernel`, not `native_decide`. The environment and compiler remain part of the trust base. `make check-data` needs the adjacent [v3/certificates.py](../v3/certificates.py) in the repository; no external data download is needed.

## 3. Checks independent of the main arguments

- Parse the negative edge lists and the separating triangle multiplicities from the TeX source. Check the lists against Lean data and the previous integer implementation. Evaluate each small vector both by a subset expansion and by signed path dynamic programming, not by a floating-point spectral calculation.
- Parse the tree diagrams. Independently apply the rooted bivariate recurrence from the manuscript. Compare all coefficients with direct subset classification. Both polynomials sum to 1,246 at $(1,1)$ including the empty subset.
- For $K_{3,n}$ compare the elementary symmetric formula with explicit four-cycle signs and six-cycle complements of matchings on every column-normalized signing for $3\le n\le7$. Compare all hull vertices by integral cross products for all multiplicity tuples with $3\le n\le60$.
- For the two Hamilton examples, run a direct traversal on the original graph, not a generator of prescribed box paths. Check every edge occurs and is avoidable, sign behavior for every proposed normal form, and the ranks of both the tour vectors and their pairwise differences by binary elimination. This does not test the asymptotic theorem by simulation.

## 4. Limits and review priorities

The drafts do not claim prior-art clearance. We checked the original statements, the publicly accessible [Zaslavsky manuscript](https://people.math.binghamton.edu/zaslav/Tpapers/npc.pdf), indexed citations and targeted searches for earlier solutions. These do not exclude independent prior work. The rank argument uses standard character orthogonality. The Hamilton construction uses a tight vertex cut, a familiar obstruction in Hamilton-space questions. The proposed exhaustive list in Conjecture 6.1 and an asymptotic meaning of “most” are different assertions. The probability model in the second draft is explicit. No manuscript has been submitted for journal review as part of these checks.
