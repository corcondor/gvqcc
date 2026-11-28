# Gray128-Reciprocal whole-circuit zero-state phase repair (diagnostic)

Pinned adopted input SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. Emitted single complete KMB SHA256 923565af8162f188b28ea1e8778a5cc12ab2574a339275818969073965571191; compressed SHA256 a69d893f84c307f16718ee9648a75b6229ece8897fae30414907f30bdd0cc6eb.

Compiler maintains a classical shadow of the fixed zero computational input, using the actual runtime public guards and HMR outcomes (no forced or selected measurements). An exact output-zero guard with 60 existing ancilla wires applies the shadow phase as correction. A same-bit measurement/guard snapshot preserves conditional HMR semantics. No classical read of a quantum input, no verifier fixture used in compiler. For nonzero restored inputs the quantum guard is false; this does not fix restoration errors or guarantee zero-phase on failed-restoration trajectories. 

900Q, 437614889 -> 482974683 ops; static paid 317994 -> 319612 (+1618). 45,359,794 inserted instructions. Independent native C++ full tape replay:
| panel | parent union | candidate union | parent phase | candidate phase | parent total paid | candidate total paid |
|---|---:|---:|---:|---:|---:|---:|
| zero S 144 | 68 | 0 | 68 | 0 | 40458077 | 40568101 |
| dense144 | 70 | 68 | 38 | 36 | 45518308 | 45634804 |
| ordinary512 | 0 | 0 | 0 | 0 | 161837651 | 162264803 |
| batch165 512 | 0 | 0 | 0 | 0 | 161856322 | 162267294 |

Dense restoration errors 68 on both. Ancilla and public mask errors zero in all tests. SDK KickMix 1.0.0 exact serialized chunk replay 32 paired shots: 16 zero-S 9->0 phase errors; 8 ordinary and 8 captured batch165 (incl lane381) all clean; executed paid 10118074->10145580. Same simulator within each complete circuit, immutable scope split, neutral chunk markers. New local Lean laws and CI; no whole-circuit formal proof.

Not cost neutral. No coherent 69-moment rank guard, no certified upstream ghost payload splice; #346 legal-state collision precludes a suffix-only restoration proof. Reject as competitive replacement under no-paid-increase constraint. Preserve adopted circuit, no main merge, official 102400 or score update.
