# early36: approximating the output phase directly from intermediate values

Baseline: early36 (36 qubits, 1,422.1875 expected paid, 33 Z rotations, minimum margin 58,803,290 ticks). The KMB itself is not in this repository; it is the user's file, derived from work by Syed Asad Ali (Apache-2.0). Scripts take the KMB path as an argument. `ext.py` needs the competition's `kickmix` module; `cross*.py` and `avail.py` need `sim.py`/`cubic.py` from the earlier probe directory.

## Cost model used
Each rotation costs 0.56·log2(1/eps) + 5.3 T, with eps = π·margin/2^64/n_rot. So:
- raising the minimum margin by a factor g saves 33 × 0.56 × log2(g) / 4 ≈ 4.6·log2(g) Toffoli-equivalents;
- one extra rotation costs about 7.2 Toffoli-equivalents, so an added rotation pays only if g ≳ 2.95;
- removing a rotation pays if the margin stays above about 0.33× the current one.

## What was tested
1. `ext.py`: replay all 3,133,452 inputs and record, besides the 33 rotation masks, the value of every wire written in instructions 6,500–8,366 (including q27–q34 and the suffix-side values): 524 features, 445 distinct.
2. `extlp.py`, `add1.py`, `swap.py`: LPs that maximize the minimum margin with the existing angles refitted plus new rotations on those features.
   - Every one of the 445 features as a rotation: at most 2.66× the margin (sample bound, so the full-domain value is no higher). Even ignoring their cost, that is at most about 6.5 Toffoli-equivalents.
   - Best single added rotation: q29 at instruction 7237, 1.18× on the sample. That saves about 1.1 and costs 7.2, so it is a loss.
   - Re-choosing the 33 rotations from the 478 columns by backward elimination returns to the current set (1.00×).
3. `droplp.py`: drop one rotation and refit the other 32 angles on the full domain (cutting planes). All 33 are infeasible. The smallest-angle rotation misses by about 0.05 tol (−28.8 M ticks).
4. `dropswap.py`, `drop2.py`: drop that rotation and add one feature rotation instead, over all 445 distinct features on the full domain. Only wires carrying the same value as the dropped rotation (q25 around instruction 7835) give back the current margin (1.00×). The best different feature, q25 at instruction 6500, gives 50.5 M ticks (0.86×), so a swap is a loss. Dropping two rotations and adding that one is infeasible for every pair tried.
5. `cross.py`, `cross2.py`, `avail.py`: the cross-time product space W⁺ = W + Σ A_t⊗A_t′ for the HMR fixups.
   - Without restrictions, 10 of 12 high-order fixups look reachable, but every factor used is the value lost at that HMR and never reappears. Its copy cannot be cleared for free, so these are invalid.
   - Restricting factors to values that reappear later, none of the 10 high-order fixups (b1180 … b2359) and none of the six uncompute CCZ fixups (b2201–b2205, b2261–b2265) is in W⁺. The rank is below the sample size, so these negatives are proofs for the windows used (300 before, 200 after).
6. `rw.py`, `greedy.py`: commutation-only cancellation over the whole circuit. 12 free-gate cancellations, no paid gate cancels or reaches an HMR. `db.py` builds a table of all ≤3-gate sequences on 4 wires, for an uphill rewrite search not run yet.

## Conclusion
Putting the phase on intermediate values instead of the final quotient bits does not lower the 1,422.1875 total: the best possible gain from the rotation side is a few Toffoli-equivalents, and every concrete add, swap or drop tested is a net loss. The cross-time product trick does not apply to the high-order or uncompute fixups once the copy has to be cleared for free.

## Uphill / template rewriting (`peep.py`, with `db.py`)
For each unconditional paid gate, gates that commute into a cluster on at most 4 wires were gathered (60-item window) and their 4-wire function (permutation plus signs) was looked up in the table of all ≤3-gate sequences. Not one cluster with 2 or more paid gates exists. Every paid gate is a single AND whose target is erased by an HMR a few gates later (or kept for the uncompute), and the next AND always needs a fifth wire or crosses that HMR. So there is nothing for a local rewrite to merge, even if it first adds gates: any saving has to come from computing fewer ANDs at the algorithm level, not from rewriting gate sequences.

## Re-check on the newer parent b1bf1923
The parent b1bf1923 (1,421.9375 expected paid) is stored in PR #687 as a byte-checked patch over early36. Rebuilt from that patch, its SHA matches. The 1-shot official verifier passes on both salts: default 59,729.62, notebook-verification 59,729.57. It has the same rotation precision and worst error as early36 (0.99857 of tol at x=716). The changes sit in the phase step (around instructions 7,100–8,300) and in part of the uncompute (16,500–17,300). The un-shift tail and the fixup region 9,300–10,900 are unchanged, so those results carry over unchanged. Re-extracting the intermediate values on b1bf1923 (449 distinct) gives an all-features bound of 2.61× the margin, below the 2.95× that one added rotation needs.
