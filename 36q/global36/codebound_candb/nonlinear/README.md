# Nonlinear (data-dependent control) resynthesis of the C5 rotation windows, candb parent

Run 2026-12-14 06:27Z-08:26Z. Parent candb (1,419.375 paid). The same windows are byte-identical in 34176c1e (tail at op offset +627, head unchanged).

Model (nl2/nl3): ops `s ^= U*(a.s+ca)(b.s+cb)`; a, b any masks over indicator+group wires, U group only, a.U=b.U=0; free row ops G at the start; output via the fixed conversion Lf/kf. Data wires must be exact on stratified samples (gen.py, N/11 per shift pattern); garbage wires (q7, q14) only need to be quadratic in all wires at the HMR (op 20252), so their phase fix-up stays free CZ/Z.

| window | paid now | target | configurations (seeds x s) | best cost (0 = success) |
|---|---|---|---|---|
| G3 20210-20240 | 7 | 6 | 7 deletions (2 x 120) | 8 (all) |
| G2+G3 20157-20240 | 14 | 13 | 14 deletions (2 x 150) | 7 |
| C3+C5 20129-20193 | 10 | 9 | 10 deletions (2 x 150) | 5 |
| 20107-20193 | 13 | 12 | 13 deletions (2 x 150) | 7 |
| head 640-726 | 14 | 13 | 14 deletions (2 x 150) | 10 |
| all five, variable length (nl3, length up to target+3, penalty per extra op) | | -1 each | 12 runs x 600 s + 4 runs stopped at ~4 min | bit mismatch floors: G3 352, joint 322, C3+C5 334, 20107-20193 352, head 588 |

No configuration reached cost 0, so no paid change.

Proof aside (z5.cpp): for a fixed sequence of transpositions, the ordered subsets contain all 5 rotations of 5 wires only with >=7 transpositions (5 and 6 exhaustively impossible). So a 5-line rotation built from controlled swaps needs 7 paid whatever the control functions are.

Search-power check: deleting one G3 op and letting nl3 re-insert one, 1 of 2 runs recovered a correct 7-op circuit in 110 s. Negative SA results are evidence, not proof.
