# Whole Gray128 short zero guard (research, not submission)

Adopted Gray128 reciprocal input hash 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. Prior phase-repair diagnostic #349 hash 923565af8162f188b28ea1e8778a5cc12ab2574a339275818969073965571191 (319612 static paid). New full KMB SHA256 0b421aa761f33ba58482039b09a5491d62e11a70d930d58e2d8a0bff2042d483. Compressed SHA256 a55b423e38aaaf2caad0b3d85dc27554cc05e803da5d42d1ec6320843b88b82e.

The first 35 consecutive nonzero-index moments of a legal support of size <=35 are zero iff all amplitudes zero, by a Vandermonde argument. On an exactly restored output, the zero-state correction guard can use 420 bits instead of 840. For corrupted outputs the shorter guard need not equal the old guard. Do not claim full-domain equivalence of failed restoration cases.

Physical suffix rewrite only: 30 groups of 14 syndrome bits; compute 13 AND per group, combine 30 group flags with 28 ANDs and CZ, then measure each group flag and condition its 12-AND reconstruction and CZ/HMR cleanup on the actual HMR outcome. No measurement postselection or forced coins; classical guards independent of the quantum input except allowed HMR outcomes. All earlier instructions unchanged. No extra quantum wires. Static guard 1618 -> 778; total 319612 -> 318772 (-840), operations 482974683 -> 482970543 (-4140).

| Actual full C++ paired panel | Previous paid | New paid | Previous/new union |
|---|---:|---:|---:|
| zero144 | 40568101 | 40498309 | 0/0 |
| dense144 | 45634804 | 45560896 | 68/68 |
| ordinary512 | 162264803 | 161996387 | 0/0 |
| batch165 512 | 162267294 | 162007662 | 0/0 |

Dense errors unchanged: 68 restoration, 36 phase, 0 scratch, 0 mask. Independent SDK KickMix 1.0.0 on same 32 shots as previous diagnostic: all four error counts zero (zero16, ordinary8, batch165 8 including lane381). SDK executed paid 10145580 -> 10128312; exact complete serialized tape run with 41 neutral split chunks in same simulator.

Compared to adopted Gray128 (317994 static), still +778 paid and +158736 executed paid on ordinary512. No competitive score gain against adopted; no official 102400 run; preserve adopted/competition artifacts and main. New local Lean 7 statements registered; no whole-KMB formal theorem. Source and full receipts supplied separately.
