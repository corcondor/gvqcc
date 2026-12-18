# D1560 width (36 -> 35 wires), rotation count, and piece 7373 - results 2026-12-18

Target: strict_d1560.kmb (SHA 5b16f31a...), 36 wires, paid 1,386.765625, cost 58,511.6856.
Exchange rates: 1 paid = 1 TE = 36 cost. 35 wires breaks even at +46.44 TE (35 x (TE+d) = 36 x TE).
One rotation = 7.15 TE. Doubling min_margin = 4.62 TE.

## 1. Where the circuit needs all 36 wires (proven)
* `quick/capacity_d1560.py`: capacity(k) = 37 - rank_GF2{1, 36 wire values}. Projected rank 37 PROVES capacity 0.
* Zero branch: 2,461 of 17,570 executed ops at capacity 0, in 315 stretches (42 clusters, ops 312..47,702).
  seed1 branch: 2,511 ops / 319 stretches; all-ones branch: 2,666 ops / 321 stretches. Same span.
* Every stretch has at least one parked (untouched) scratch wire; a greedy cover needs only 5 evictions
  (q25 @312-371, q28 @1624-9078, q28 @9146-11327, q24 @15911-17899, q28 @18311-47702).

## 2. What sits on the 36th wire: the exponent's range flag
* q25 before op 391 and q28 from op 926 to 13,205 hold S = [x < 2^14] (weight 16,383).
* q28 from 17,652 to 48,263 holds V3 = [2^6 <= x < 2^14] (weight 16,320).
* At op 48,263 the exponent L = floor(log2 x) is held in exactly five wires (q27, q13, q17, q28, q29), an injective
  code for L = 0..21. q28 is one bit of that code, not a spare copy.

## 3. Eviction costs (`quick/evict_cover.py`, `quick/cubic_probe.py`)
* 890 parked value-instances classified at the op where each is needed again:
  0 affine, 112 quadratic (cost 1..11 by alternating rank), 778 degree >= 3.
* Only 100 of 315 stretches can be covered by an affine/quadratic value; stretches 62..257
  (ops 7,272..22,101) have none.
* S@9085, S@13205, q24@18232, q29@18214, q34@17690, V3@48263: none is cubic in the other 35 wires
  (exact 'not in span' over 7,176 monomials) -> each rebuild costs >= 3 paid.
* Rigorous lower bound for a 35-wire version of THIS schedule: 13 extra paid (5 evictions: 1 + 3+3+3+3).

## 4. The decisive test: can the flag be rebuilt at all? (`quick/determined_probe.py`)
Is the evicted value a FUNCTION of the other 35 wires (over all 3,133,452 inputs)?
| value | rebuildable | input pairs with identical other-35 state but different value |
|---|---|---|
| q25 @391 (S) | no | 3,072 |
| q28 @9085 (S) | no | 12,177 |
| q28 @13205 (S) | no | 12,177 |
| q34 @17690 | yes | 0 |
| q24 @18232 | yes | 0 |
| q29 @18214 | no | 14 |
| q28 @48263 (V3) | no | 12,177 |
12,177 is exactly the number of pairs (x, 256x) with 64 <= x <= 12,240: the same normalized mantissa with
exponents L and L+8 (L = 6..13), which the other wires do not tell apart. The flag is the ONLY place the state
records that difference, so evicting it is impossible at any price.

### 4b. All 890 parked values (`quick/determined_all.py`, 810 s)
* 450 of 890 are rebuildable (a function of the other 35 wires at their next use).
* Two capacity-0 stretches have NO rebuildable parked value: 264 (ops 27,179..27,192) and 314 (ops 47,669..47,702).
* Cheapest cover of the other 313 stretches by rebuildable SCRATCH values, rebuilt at the next use, in lower bounds
  (affine 0 / not affine 1 / not quadratic 2 / not cubic 3): >= 56 paid with 39 evictions.
* **CORRECTION (synthesis 7.4-7.5):** that census skipped the 1,438 parked x-register value-instances. With them
  (lazy exact determinedness + quadratic tests): **>= 47.0 paid / 35 evictions**; if evictions ending in an HMR are
  free (their debt is repaid in every branch): **>= 40.0 paid / 37 evictions** - BELOW the 46.44 break-even. At
  stretch 314 (ops 47,669..47,703) 19 wires are determined by the other 35 at every state and >= 17 of them are
  unused by that op (`atg/synth_probe/run314_det.py`), so it is coverable at op level.
  => 35 wires is NOT excluded by these lower bounds. Real costs are higher (reads by diagonal gates and in other
  branches, actual AND counts above degree-1, handoffs); an actual 35-wire schedule was not built.
* Not covered by this bound: op-level covers (evict a touched wire between its touches) with a freely chosen
  rebuild point. Also, the parked-wire lists ignore reads by diagonal gates (CZ/Z/CCZ/Z_POW) and conditional
  reads in other branches (found by the synthesis agent) - real covers are harder, not easier.

## 5. Rotation count (`angle/droprot/drop_lp.py`) - closed with proof
Active-set LP to the exact optimum over all inputs, other 32 (31) angles free:
* drop rot16 (smallest, 0.39 x tol_min): best margin -38,987,482 -> infeasible.
* drop rot25 (0.84 x tol_min): -186,261,393 -> infeasible.
* drop both: -288,110,492 -> infeasible.
Break-even would have been +18.2M (32 rotations) / +5.6M (31). All 33 rotations are needed with this arithmetic.
The angles are a plain binary expansion 2^60 .. 2^27.85 (units of 2^-64 turn); the arithmetic's own error uses
~90% of the tolerance at the worst inputs (s7_depth: the result is off by ~2-3 LSB there).

## 6. Piece 7373..7399 (the -1 paid lead) - closed
* Min degree over the care set in the entry wires = 4 -> 3 ANDs is minimal there.
* Single extra wire combinations that lower the degree: only q9^q24, q34, q34^q9^q24 (chargen.py).
* Complete 2-AND searches: entry+{q9^q24}: 179,049,816 programs, 0; entry+{q34}, entry+{q34^q9^q24}:
  2.8M each, 0; joint entry+{q9^q24, q34}: 22,394,200, 0 - both branches (`r2/piece7373/joint_result.json`).
* Not covered: 2-AND programs using two foreign combinations outside span{q9^q24, q34}.

## 6b. Rotation REWIRING (`angle/rotdict/`) - which wire values the 33 rotations act on
A Z_POW on wire q right after op k adds theta * v_{q,k}(x): any deterministic wire value can carry a rotation at
zero paid. Dictionary: every top-level, unconditional position whose value is identical in the zero, all-ones and
seed-7 branches - 17,595 positions, 10,676 distinct planes.
* Screen with the other angles fixed (`screen.py`): in every replacement slot (the 6 smallest rotations), the only
  plane reaching 58.8M is the one already used; the next best is -107M (slot 16) or worse. No 32-rotation pair
  (best -183.5M, need +18.2M) and no 34th plane (none above 58.8M without refit, need 172M).
* Exact all-angle refits of the top alternatives (`swap_lp.py`): 34th plane (16106,q15) -> 58,803,291.88
  (unchanged); slot 16 <- (590,q21) -> -38,987,481.8 (= drop-only); slot 25 <- (16106,q15) -> -186,261,393
  (= drop-only); slots 16+25 <- (16106,q15) -> -288,110,492 (= drop-both).
* Dual certificates (`rot_dual.py`) for all 8 configurations: support 25-28 inputs, sum lambda = 1, orthogonal to
  every kept plane to 1e-13. 364-532 planes per configuration have zero reduced cost and are closed exactly.
* Subset-relaxation upper bounds for every other plane (`rot_ub.py` -> `rot_ub.json`, `rot_ub.out`): per
  configuration, the LP over the 3,000 smallest-slack inputs at the optimum (certificate support included) plus one
  new column, warm-started HiGHS (scipy's bundled `_Highs`: add column, re-solve, delete), ~6,900-7,000 distinct
  columns per configuration. A subset LP can only over-estimate the all-input optimum, so UB < need closes a plane.
  Planes with UB >= need (33 over all 8 configurations) were re-solved exactly over all inputs (`swap_lp.py`):
  - A (34th rotation, need 172M): max UB 80.5M at (5758,q4) -> all closed.
  - Slots 16/25/10/0/17/31 (need 58,803,291): 19 flagged. 12 are the slot's own wire read a few ops earlier
    (16362/16448 q25; 16910/16363 q31; 16175/15884 q25; 15891/15884 q31; 16455/16454 q15; 17143/17142 q18) and
    reproduce 58,803,291.88 exactly. 7 are worse: 53.0M (16356,q25); 50.5M (10142, 9013, 9011, 17257 on q25);
    -3.93e9 (16376,q3); -3.91e9 (17098,q3).
  - D2 (slots 16+25 -> one plane, 32 rotations, need 18.2M): 14 flagged, all negative in the exact LP; best
    -38,987,482 (16363/16910 q31 = slot 25's own value, i.e. the same as dropping slot 16).
  => No single-plane swap, two-into-one merge or 34th rotation over the 10,676 deterministic planes lowers cost.
  Same formulation as all angle LPs here: each input's integer turn (wrap) fixed as in the parent; floating-point
  HiGHS (default tolerances) for the bounds, exact all-input LP for every flagged plane.

## 7. T gates
21 static T (3 unconditional + conditional CS blocks: T,T,CX,T-dagger = controlled-S at 0.75 TE, the cheapest form
in this cost model; an ancilla+S version costs 1 TE). Total T cost 2.72 TE; no saving found.
