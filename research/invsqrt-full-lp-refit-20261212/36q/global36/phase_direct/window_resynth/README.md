# Window search on b1bf1923 (paid 1,421.9375): delete paid gates, repair, price the phase

Before: the earlier folders tested fix-up folding, late quadratics and product relations one idea at a time.

After: every paid gate and every small group of nearby paid gates was deleted, the circuit was repaired with at most one or two new CCX plus free CX/X, and the leftover phase was priced as bit-conditioned CCZ fix-ups. No group gave a saving that survives a large-sample check. No KMB is included; the scripts read the circuit from a local path.

How each trial works (`del4.py`, `del4p.py`, `del5.py`, `del6.py`):
1. Run the original circuit and the modified one side by side on a sample of inputs with the same measurement random stream.
2. Stop as "rotation" if a Z_POW input differs, "bits" if classical bits differ, "long" if the difference never vanishes.
3. Repair: if after the last deletion one or two wires differ, fix each with one CCX of other live wires (with X on controls) plus CX.
4. Phase: collect the phase difference per condition mask. A mask's phase is free if it is quadratic in the live wires at some later stack-empty time, costs one CCZ (probability of the mask) if it is quadratic plus one cubic, otherwise the trial fails.
5. Saving = deleted weight − new CCX − CCZ cost. `del6.py` restricts the quadratic test to the mask and flags trials where the sample under the mask is too thin; flagged trials are rerun with 24,000 samples.

Results (counts of deletion groups):

| Search | Groups | Positive after checks |
|---|---:|---:|
| Fix-ups: defer, merge pairs, CCZ dependence (73 bits, 79 CCZ, windows 30/100/300) | – | 0 |
| Single deletions (`del3b`, `del6`) | 1,462 | 0 |
| Pairs within 300 lines, ≤1 CCX repair | 34,197 | 0 |
| Triples within 60 / 61–100 lines, ≤1 CCX | 17,715 / 30,018 | 0 |
| Triples within 100 lines, ≤2 CCX (two wires) | 47,733 | 0 |
| Quads within 40 lines, ≤2 CCX | 15,478 | 0 |
| Consecutive 3–8 paid gates | about 1,460 each | 0 |
| Product relations (163, 16 with ≥5 products) × 37 landing wires (`rel4.py`) | 6,031 | 0 |

Rough pricing (`del4p.py`, each nonzero condition = one CCZ) showed 13 groups with 0.12–0.25 saving. Proper pricing (`price_fix.py`) shows each needs more than one CCZ on one condition (bits b2359/b2363, b2357/b2363, b1380, b1388, b2107), so none is realisable.

Pricing fix (`del6.py`): the earlier scripts mixed an unmasked HMR value with bit-masked fix-up contributions under one condition key. `del6.py` keys the phase by the real condition mask and tests "quadratic" only on samples where the mask holds. Masks that hold on few samples make that test meaningless, so such trials are flagged and rerun with 24,000 samples.

| Rerun with `del6.py` | Groups | Flagged | Positive after 24,000-sample recheck |
|---|---:|---:|---:|
| Singles | 1,462 | 25 | 0 |
| Pairs within 300 lines | 34,197 | 146 | 0 (best 0.0016, sampling noise) |
| Triples within 60 lines | 17,715 | 78 | 0 |
| Consecutive 3–8 (plus a 400-pair gap rerun) | about 1,460 each | 144 | 0 |

The flagged groups sit in the conditional recompute blocks around lines 11,700–13,000: each deleted conditional CCX needs a conditional CCZ of the same probability, so the saving is zero.

Window bounds (`bound2.py`): 1,063,611 windows contain ≥5 paid gates. With erased values counted, 17,350 of the 51,858 windows of 5–40 gates have a lower bound below their gate count; these are where a resynthesis could still save, and the deletion groups above cover them only partly.

Sample caution: several fix-up values are nonzero on only a few thousand of the 3,133,452 inputs, so a sample can call them zero. Every candidate must be rechecked on the full domain before a KMB is built.
