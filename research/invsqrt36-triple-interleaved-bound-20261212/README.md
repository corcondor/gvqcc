# InvSqrt36: interleaved phase-cleanup bound for the fixed eleven products

Parent: `joined_merged36.kmb`, commit `8c5169ac58c80826f87c0cefb6f90f109a4baa69`, operations [18961,19206), zero-based after declarations. Parent SHA-256 is checked by the script. Arithmetic and boundary truth columns are checked against the 768 legal witnesses in the sibling terminal-bound directory.

Run: `node verify.mjs /path/to/joined_merged36.kmb` (Node.js 18+, no dependencies).

## Result

- No route at expected repair paid 2.25 or below in the stated relaxation. At 2.25, 48 distinct canonical states were visited; the backwards search stops at B19, not just after B21. The lower bound applies even when the erasable directions are arbitrary affine combinations and any number of erased directions can be batched at a cut.
- The relaxation allows each active correction branch all polynomials of degree ≤ k+2 for k paid, regardless of whether an actual k-paid synthesis or width-20 layout exists. At 2.5 the relaxation has a route (not a KMB and not an upper bound on realizable cost).
- The obstruction at B19 requires three more independent local affine directions, even after granting all 17 untouched external wires from the exact parent for free (one or two still fail). Of the 1,395 three-dimensional subspaces of the six-dimensional local quotient, only two pass the quadratic pretest without external wires. The second, spanned modulo H by B1, B10, B9 XOR B16, admits a one-product equation for B19 on the 768 rows. This is not a claim that those directions can be preserved and cleaned cheaply.
- No new circuit, official verifier run, or score improvement.

## Model

Coordinates B2 and B5 denote the output-replaced affine forms after the preparation described in the sibling proof. Other B coordinates use the published product numbering. At reverse cut j a subspace S represents the values retained after an erasure. A batch of independent directions g_i with unbiased HMR coins incurs target sign XOR_i m_i*g_i. In the relaxed model its price is bounded below by the mean over the entire group of the least degree relative to S minus two, floored at zero. For the stated gate set a sign branch with k paid has degree at most k+2: each nonlinear Boolean update costs one AND; evaluating the final sign monomial requires up to two factors for a free CZ or three for a CCZ counted in k. This bound is used only for pruning. Zero-cost closure is computed via the intersection of the trace span with the quadratic span of S. For batches the polynomial-degree filtration is linear, so the weighted price cannot decrease when extending a batch; if its maximum nonzero degree cost is d, at least half the group has cost d. Both facts justify enumerating only the affordable subspaces. The implementation grants free closure greedily and allows width beyond the actual limit, both relaxations. A backwards crossing removes the newly appended product coordinate only if the factors/offset can be formed from the previous retained span; B21 also permits overwriting B8. In the special case of the one-product B19 probe the quadratic test is only necessary until an actual factorization is checked.

Scope: the eleven product equations and their original order, fresh append or the specified B21 overwrite, a fixed schedule of batches with repair local to the current cut, no retained paid helper across cuts, and no side-wire participation in the full schedule. The separate B19 loanee test does permit all untouched wires. These statements do not rule out different products/order, deferred repair across multiple arithmetic cuts, helpers whose erasure is shared, angle changes, or a different width-36 circuit model.

Original InvSqrt circuit builder: Syed Asad Ali. See NOTICE and LICENSE in the pinned parent directory.
