# Prior-work audit and B19 counterexamples

Read 112 files at the revisions in [inventory.tsv](inventory.tsv) and the PR descriptions for [#405](https://github.com/corcondor/gvqcc/pull/405), [#476](https://github.com/corcondor/gvqcc/pull/476), [#569](https://github.com/corcondor/gvqcc/pull/569), and [#685](https://github.com/corcondor/gvqcc/pull/685). This is a targeted audit of the related InvSqrt paths and not a claim about all unpublished or unreferenced branches.

| Existing search | Overlap and limit |
| --- | --- |
| `pair/triple.py` and `pair/TRIPLE.md` | Same 11 products, the same 768 reachable word coordinates, and the same algebraic-degree closure idea. The prior 1.5 expected bound assumes individual repairs and does not solve the batched budget and individual data-cut crossing together. |
| `triple_shared.py` / `receipts/triple-shared.json` | Same target and shared cleanup question. It tests an inherited direction after outputs and adds self-erasure of the shared product. That specific terminal scan was not rerun. |
| `schedule.py` and `signs.py` in suffix-rows | Affine state retention and shared repair themselves are not new. These search the earlier high-adder section, not the B19 crossing of the last three rows. |
| `bellman.py`, `closure.py`, #405, #476 and #569 | Prior reverse search, phase-debt states, product lifetimes and delayed erasures. This result is not novelty for any of those ideas. |
| `pair_cegis.py`, `observability.py`, `phase_debt.py`, `debt_span.py` | Earlier window searches on the predecessor, arithmetic outputs and deferred sign spans. No repeat of those candidate generators. |
| `invsqrt36-shared-factor-20261212/carry` | Prior DP with spaces of retained carry XORs over 13 rows. This result does not claim that retaining affine combinations is new. |

## New evidence in this comparison

1. The relaxed search charges each possible XOR of a same-cut measurement batch by its minimum sign degree; it also checks availability of the original factors at every arithmetic crossing. With correction budget 2.25, the two relaxed states reaching B19 have the same 14-dimensional span and neither can cross B19.
2. Strip B19 from that span, calling the 13-dimensional remaining span H. Grant all 17 physically untouched side wires. Legal inputs 263 and 391 agree on these coordinates but give different B19. Inputs 431 and 559 likewise agree but differ in B20 and B21. Thus the missing information cannot be recovered from those columns by any function, not just a quadratic.
3. On this witness panel, B1 modulo H is the only single local affine direction that separates all colliding inputs for the tuple. It does not make the final computation cheap: with H, B1, and all 17 side wires, B20 and B21 are independent modulo the quadratic span. In a two-AND circuit, the first new AND is quadratic and only the second could supply a cubic direction. Consequently both required directions cannot be computed in two ANDs from that state. A direct two-AND expression for B21 by itself is verified as a countercheck, but it does not produce B20. This is not a layout or repair-cost result.
4. To reopen this window, change the data computation or preserve useful nonlinear information earlier instead of another B19-only factorization on the same columns. Compare the quotient rank of both downstream outputs before attempting KMB integration.

No circuit or score improvement is asserted. Verification uses the pinned KMB and reachable-word witnesses, with polynomial identities asserted in `verify.mjs`.
