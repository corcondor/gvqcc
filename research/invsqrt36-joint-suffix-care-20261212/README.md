# InvSqrt 36Q: joint suffix care-set synthesis (REJECTED)

Original circuit author: Syed Asad Ali. See inherited [NOTICE](../invsqrt36-conditional-arithmetic-20261212/NOTICE) and [LICENSE.txt](../invsqrt36-conditional-arithmetic-20261212/LICENSE.txt). Fixed parent commit `8d8824df57fb8d9d074f1f367a46c7482a13c5d6`, parent KMB SHA-256 `48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4`. No merge, adoption, or submission.

## Decision

**No valid improved circuit.** Parent expected paid 1427.6875, 36Q, 33 precision rotations. Rejected full KMB `REJECTED_1426.kmb` has expected paid 1426.6875 by unchanged guards and deletion of one unconditional CCX. It has 608 restoration errors even on the all-zero measurement history; b88-only sign discrepancy 734409, b1987-only 196001. The b87-only sign discrepancy is zero after adding the exact local CZ. Do not submit. No official candidate shots.

## Boundary observations

Zero-based parent binary op indices. Three adjacent carry rows [19596,19812), [19812,20053), [20053,20235) have paid 12, 11.5, 11, total 34.5. BDD expected cost is saved in cost_receipt.json.

- First product at 19601 (q9 q8 into q14) produces L. Its value is used in updating q9/q20 and computing K, and separately for b87 and b1987. The full 36-wire exit cannot be treated as a constraint on L alone: forcing its update to 0 or 1 leaves a difference on only 98773 legal inputs at 20235. The all-domain single affine substitution has rank 30 vs 31 after augmentation, so no such substitution at this port with remaining arithmetic fixed.
- Next product at 19625 (q20 q9 into q7) produces K jointly with L. For either value of first update, some second update gives the same 36-wire exit on every legal x in the fixed all-zero history. The second update is forced on 491496 inputs, independent of first update. On that care set, the **XOR of the two updates** must equal a target function T. Elsewhere neither update is required by this data-only contract. This relaxes individual carry equality, not the phase or all-history requirements.
- q15 from the 19635 carry is independently observed by later arithmetic on the sampled three-row data exit. Other data-carry classifications remain dependent on chosen cuts and history.
- Conditional recomputation CCX at 19763,19781,19994,20012,20171 serve measurement sign/restoration; together expected 2.5 paid. Not deleted. b87, b88 and b1987 are independent sign obligations in the selected interval. The fixed-arithmetic suffix sign screens were not the final synthesis method.

## Joint synthesis and lower bounds

With one paid product allowed across ports 19601/19625 (all intermediate data gates affine), T must be expressible as L + AB with affine forms. On the care set the XOR of updates is the required function; the slope in the first update is 1. The rank of the affine columns is 32 and adding T raises it to 33. Thus **at least one nonlinear product** in this restricted fixed-outer-arithmetic model. The quadratic span is consistent, not a proof of one-product realizability. General rank-2 completion remained unknown. On a 16384-point panel the full exit of [19596,20235) had 10 independent nonlinear data functions over the affine entrance space, giving a lower bound of 10 data-generating paid operations in that particular measurement history (NOT an expected cost or total phase-inclusive lower bound). It is not sufficient to close the gap to parent 34.5.

Single-port sample screening: 183 cases, one apparent affine solution; all-domain failed at x=11782. Joint two-port search: 320 cases, 13 first-port affine solutions and 11 sample second-product solutions. Four selected pair candidates were tested using full-domain constraints, none yielded an accepted solution. The specific factor search for 19601/19625 used 496 one- or two-wire XOR first factors; 4 passed the 2601-point screen, none survived full-domain CEGIS. The best rejected equation had 608 data errors. Arbitrary long affine factors are not excluded. 495839 raw-input cube trials gave 2772 affine 4-flats and no rank-four witness. 54611 care rows were reduced to 427 independent lifted constraints. libz3 returned UNKNOWN at a 25 s timeout on those 427 rows. An earlier 512-row sample was SAT only. No global lower bound of 2 products was established. No repeated q14 storage or fixed S/T repair was counted as progress.

## Reproduce

From this directory, with Node.js and Python 3 (standard library; libz3 for SAT):
```sh
P=../invsqrt36-conditional-arithmetic-20261212/path36.kmb
node cost_audit.js "$P"
node single_port.js "$P"
node audit_pair.js "$P"
node factor_cegis.js "$P"
node quadratic_basis.js "$P"
python rank1_smt.py quadratic_basis.json
python build_rejected.py
node replay_rejected.js
```
Actual JavaScript calculations and local libz3 checks are recorded in the receipts. Python generator is an independent reproducibility route and has not been executed in this session. The KMB was generated directly, re-parsed, and independently replayed in JavaScript; official verifier and all-history equivalence are not claimed. For future work the next target is the **joint nonlinear rank completion with the b88 phase function included as a second output**, not another sparse factor search with data-only constraints.
