# Integer pair-rank bound ("code bound") on candb (1,419.375 paid, SHA 1aecded0…e447)

Round 2026-12-14 03:36Z–. No KMB files here (Apache-2.0 derivatives of Syed Asad Ali's work stay out of the repo).

## Model
Inside a window, every paid op is a pattern-controlled transvection I+u w^T (CSWAP, or CCX with CX fan-in/out),
control = any function of the exponent pattern e (free via CX into q21/q23). Free CX layers anywhere.
Garbage wires that are HMR'd right after (q7, q14 in the tail) are excluded from the outputs (rb3e.py, EXCL=...).

Pair-rank requirement r(a,b) = rank of (N_a - N_b) on V_a ∩ V_b (rb3x.py). Each op separating a,b changes it by <=1.
- LP over cuts (old bound).
- New: integer version. Op k gives each pattern a bit; pattern p gets a codeword c_p in {0,1}^L; need
  Hamming(c_a, c_b) >= r(a,b). Exhaustive DFS with coordinate symmetry breaking (code.cpp; code.py without symmetry agrees).

## Results (paid now / LP / code bound)
| window | content | paid | LP | code |
|---|---|---|---|---|
| 20210–20240 | 5-wire C5 rotation (q15,q18,q20,q34,q35) + correction CCX 20234 | 7 | 6 | 7 |
| 20165–20193 | 5-wire C5 rotation (q12,q15,q16,q21,q26) + correction CCX 20187 | 7 | 6 | 7 |
| 208–640 | head odd-bit shift, 14 CCX | 14 | 13.5 | 14 |
| 640–726 | head even-bit C5/C4/C3 CSWAP | 14 | 13 | 13 |
| 20107–20157 | two C3 | 6 | 6 | 6 |
| 20079–20129 | two C4 + C3 | 11 | 11 | 11 |
| 20129–20193 | C3 + C5 + corr | 10 | 9 | 9 |
| 20107–20193 | C3 + C3 + C5 + corr | 13 | 12 | 12 |
| 20107–20240 | ... + second C5 + corr | 20 | 18 | 18 |
| 20079–20240 | whole tail | 28 | 26 | 26 |
| 208–726 | whole head (after thermometer) | 28 | 26.5 | 27 |
| 20157–20240 | both tail C5 + corr (G2 and G3) | 14 | 12 | 12 |

Every single block is tight. The remaining gaps only appear when independent blocks are combined: the bound then lets
one op count for block A on some pattern pairs and for block B on others. Requirements are additive across blocks
(checked pair by pair for 20129–20193).

Other checks
- Pure transpositions on 5 points: no word of 6 contains all four nontrivial rotations of a 5-cycle (c5.cpp, 10^6 words).
- tsa*.cpp: simulated annealing over pattern-controlled transvections with 64-sample signatures per pattern.
  8 wires: reproduces the current 7 and finds 7 on its own; at 6 best mismatch 2 (consistent with the proof).
  10–11 wires: cannot rediscover the current solution (search too weak).
- conv.py turns the real op list into (G, conjugated transvections); tsa5.cpp starts from it, deletes one op and anneals.
- Caveat: bounds hold for pattern-controlled linear ops; data-dependent nonlinear controls inside a window are not covered.

## Round of 2026-12-14 05:20–06:30Z: searches on the gaps
- Requirement matrix of 20157–20240 is exactly twice the single-group matrix (req_g2e = req_g3e). Single needs 7 (6
  infeasible), doubled needs only 12 (11 infeasible): the gap is the integrality slack of one C5 (LP 6, integer 7).
- Pure permutation model (drop degenerate domains): rotations 1..4 of the doubled 5-cycle are pairwise at rank
  distance 8, so 5 codewords (with identity) need pairwise Hamming distance 8. Plotkin: A(12,8)=A(13,8)=4 < 5, so the
  strict version needs 14 ops = current. Any saving must come from the degenerate patterns p2–p4 (requirements 6,6,4)
  and from ops that mix both groups (block-separable ops give 7+7).
- Delete-one-and-repair searches (start from the real circuit, one op removed, anneal G, ops and, in tsa8/tsa9, the
  pattern-to-op assignment):
  - 646–722 (14 ops, 12 wires), tsa5: best mismatch per deleted op 4,8,12,4,8,8,17,4,4,20,12,8,12,8. No solution.
  - 20129–20193 (10 ops), tsa5, 2 seeds: best 4. No solution.
  - 20107–20193 (13 ops, 11 wires), tsa5: best 6,6,10,6,6,6,4,12,8,4,12,11,10. No solution.
  - 20157–20240 (14 ops, 15 wires, fresh q7 and q14), tsa9 (assignment also annealed, reset to best every 5e5 its,
    2 seeds x 90 s): best per deleted op 4,13,4,13,13,10,12,4,6,12,18,10,8,14. No solution. The best-4 states leave
    one pattern (p4) wrong on two wires by a data bit, i.e. exactly one missing controlled swap.
  - 20129–20193 again with tsa9 (2 seeds x 60 s): best 6,6,6,4,4,4,4,6,10,10. No solution.
  - tsa8 with T0=1.0 drifted to cost ~75 and never came back; tsa9 (T0=0.5 with resets) reaches 4 in seconds.
- relax2 (exact transposition DFS) on 646–722 with m=13: stopped after 75 min without an answer; each extra op multiplies
  the work by about 200 (9 wires: m=8 1.2 s, m=9 266 s).
