# early36: resynthesis search with the products allowed to change

Baseline: early36 (36 qubits, 1,422.1875 expected paid). The KMB itself is not in this repository; it is the user's file, derived from work by Syed Asad Ali (Apache-2.0).

## What was searched
1. Every 60-instruction window from the normalization through the suffix (`scan.py`, `col.py`): paid count versus the span lower bound.
   - Adders and comparison columns already sit at their bound (new directions = AND count).
   - The only window with real slack is the final barrel un-shift, instructions 19805–19935: 22 paid against a span bound of 16–17.
2. That window rewritten as a family of linear maps indexed by the shift value (`fam.py`, `famrank.py`), then extracted as 22 transvections controlled by affine functions of the select wires (`tv.py`). They split into 8 independent blocks.
3. Simulated annealing that accepts worsening moves (`sa.py`). It drifted to the empty list and never came back to exact solutions.
4. Exhaustive search over all 2-gate replacements for the two 2-wire blocks (`exh.py`). No solution, so 3 is the minimum.
5. A pair-rank lower bound (`pairlb.py`, `pairilp*.py`). For any two shift values s, s', the number of gates whose control differs must be at least rank(P_s P_s'^-1 − I). Minimizing over all gate-control patterns with an ILP gives:
   - affine controls: 22 for the whole window, equal to the current 22;
   - arbitrary Boolean controls, with their precompute cost ignored: 21. Any non-affine control costs at least 1 more AND, so the total is still at least 22.

## Conclusion
Under the model "one paid gate = one transvection controlled by a function of the select wires", the un-shift window is already optimal at 22. No local resynthesis lowers the 1,422.1875 total. Not covered: gates with data controls whose nonlinearity cancels, and reuse of a select product that already exists earlier in the circuit.
