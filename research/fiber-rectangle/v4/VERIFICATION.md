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
| Theorem 2, graph conclusion | **Proved in Lean for every order at least eight.** | [Reduction](lean/NCV/Reduction.lean), `Collision`, `BlockCount`; [Completion](lean/NCV/Completion.lean), `NCV.Tour.collision`, `blockCount`, `collisionViaBlocks` |
| Larger fiber bound, Theorem 4 and the Hamilton paper | Paper proofs only, with finite checks | [verify.py](verify.py), [checks.json](checks.json) |

### Closing the original formalization gap (Part V)

`NCV.Reduction.on_edge` connects the lists to the negative edges of the actual complete graph. `Collision n` asks for two simple negative lists whose `graphVector` values coincide and which are not related by any permutation and vertex switch. `graphVector` uses the same walk-based definition as the dimension proof. The endpoint `NCV.Tour.collision (n : ℕ) (hn : 8 ≤ n)` has **no counting premise**.

1. [Tour](lean/NCV/Tour.lean) and [Contract](lean/NCV/Contract.lean) use permutations of the naturals cycling on a specified finite vertex set and fixing the complement. To contract a forced arc $a\to b$, remove $a$ and left-multiply by the transposition $(a\ b)$. The inverse inserts $a$ immediately before $b$. [TourFinite](lean/NCV/TourFinite.lean) and [TourCount](lean/NCV/TourCount.lean) give finiteness and the unweighted count, including singleton states.
2. [OrientationWalk](lean/NCV/OrientationWalk.lean) and [Orientation](lean/NCV/Orientation.lean) prove that at length at least three, forgetting the direction maps these permutations onto the simple cycle edge sets with exactly two elements per fiber. [SignLink](lean/NCV/SignLink.lean) proves the sign correspondence.
3. [Weights](lean/NCV/Weights.lean), [Polynomial](lean/NCV/Polynomial.lean), [Evaluate](lean/NCV/Evaluate.lean), [Exact](lean/NCV/Exact.lean) prove the integer recurrence and connect it to actual counts. Multiplying by a sign factor subtracts twice the sum restricted to tours hitting the arc. The factor four in `graph_value` accounts for two orientations and a sign change of two.
4. [Small](lean/NCV/CoefficientsSmall.lean) and [large](lean/NCV/CoefficientsLarge.lean) certificates and [their combination](lean/NCV/Coefficients.lean) check equality of the new totals. The tree calculation is split into branches. `eval%` proposes intermediate numerals; `decide +kernel` verifies those equalities. No trust in a native result is required.
5. [TableMatch](lean/NCV/TableMatch.lean) and [Completion](lean/NCV/Completion.lean) additionally prove the old `BlockCount n` for the exact selected witnesses and every $n\ge8$. This is not a claim that the old endpoint/interior program has been verified on **arbitrary** lists. The graph theorem itself uses a different computation and is independent of this last comparison.

The Lean proof of separation for the trees uses a different invariant from the paper. A vertex of degree one in the source and another vertex on the opposite side of a nonconstant switch would have to cover all vertices by their four negative neighborhoods before and after switching. Their degrees sum to at most 10. For ordinary isomorphism, the sum of the degrees of the neighbors of vertex 1 of A is 8; it is at most 7 everywhere in B. Both lists are interpreted as having no additional negative edges when padded.

## 2. Reproduce

Use Lean **4.19.0** via elan, with mathlib pinned by [lake-manifest.json](lean/lake-manifest.json) to `c44e0c8ee63ca166450922a373c7409c5d26b00b`. Install GNU Make, Python 3.10+ and a TeX distribution with pdfLaTeX, Latin Modern, AMS, geometry, booktabs, fancyhdr, microtype, hyperref and TikZ. On Ubuntu the TeX packages used here were `texlive-latex-recommended texlive-fonts-recommended lmodern texlive-pictures`. From the repository root:

```sh
cd research/fiber-rectangle/v4
(cd lean && lake exe cache get)  # first run; downloads pinned dependencies
make check
```

`make pdf`, `make lean` and `make check-data` run independently. The TeX sources share `paper/layout.tex`. `make lean` builds the local library, invokes `lean/Audit.lean`, and compares its output to [lean-audit.txt](lean-audit.txt). The expected axiom report contains only the standard `propext`, `Classical.choice`, `Quot.sound` or subsets thereof. The large closed finite computations use `decide +kernel`, not `native_decide`. A cold build of these coefficient proofs can take several minutes and multiple GiB of RAM; the cache command obtains mathlib, not the proofs in this project. The environment and compiler remain part of the trust base. `make check-data` needs the adjacent [v3/certificates.py](../v3/certificates.py) in the repository; no external data download is needed.

## 3. Checks independent of the main arguments

- Parse the negative edge lists and the separating triangle multiplicities from the TeX source. Check the lists against Lean data and the previous integer implementation. Evaluate each small vector both by a subset expansion and by signed path dynamic programming, not by a floating-point spectral calculation.
- Parse the tree diagrams. Independently apply the rooted bivariate recurrence from the manuscript. Compare all coefficients with direct subset classification. Both polynomials sum to 1,246 at $(1,1)$ including the empty subset.
- For $K_{3,n}$ compare the elementary symmetric formula with explicit four-cycle signs and six-cycle complements of matchings on every column-normalized signing for $3\le n\le7$. Compare all hull vertices by integral cross products for all multiplicity tuples with $3\le n\le60$.
- For the two Hamilton examples, run a direct traversal on the original graph, not a generator of prescribed box paths. Check every edge occurs and is avoidable, sign behavior for every proposed normal form, and the ranks of both the tour vectors and their pairwise differences by binary elimination. This does not test the asymptotic theorem by simulation.

## 4. Limits and review priorities

The drafts do not claim prior-art clearance. We checked the original statements, the publicly accessible [Zaslavsky manuscript](https://people.math.binghamton.edu/zaslav/Tpapers/npc.pdf), indexed citations and targeted searches for earlier solutions. These do not exclude independent prior work. The rank argument uses standard character orthogonality. The Hamilton construction uses a tight vertex cut, a familiar obstruction in Hamilton-space questions. The proposed exhaustive list in Conjecture 6.1 and an asymptotic meaning of “most” are different assertions. The probability model in the second draft is explicit. No manuscript has been submitted for journal review as part of these checks.
