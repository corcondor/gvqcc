# Gray128 fusion: #354 + #356 + #358

Research only; not a submission candidate. Parent adopted Gray128-Reciprocal raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. Input #358 gauge+cubic SHA256 c474b570de24e93cfcf7071f858e0cd8890a01195ab45aff5ae7f8cee0679932. Recompile #354-style zero-state shadow and fresh Toeplitz56 phase correction over the actual optimized full tape, rather than copy a shadow from the old tape. Also compose #356 reversible ghost chart, with G=X^2+1301X+2602 over GF4096 (0x1053). Chart adds 9951 CX in each direction; preserves the first 24 bits and subtracts their companion recurrence from subsequent 816. Then apply systematic fresh 56x784 Toeplitz shear, phase guard, and inverse transformations. On a nonzero pure ghost, all transformed coordinates beyond first 24 vanish and the systematic hash is nonzero deterministically. Other fixed nonzero outputs have collision probability at most 2^-56 under independent uniform HMR coins; no full-domain decoder correctness claim.

Final raw SHA256 82788dc9dc99c2e4ab62e08d44dce1879f4fe89abb1f0a5555c1565ef2085146. 900Q, 318030 static paid, 581854676 ops. Versus #354 (318048 paid, 483056345 ops), -18 static paid, +98798331 ops. Compared with unrepaired adopted 317994, still +36 static paid. No claim that the extra instructions are justified.

Full independent bit-parallel replay with matched original HMR coins and independent new coins:
| panel | n | #354 recorded paid | fusion paid | fusion restoration/phase/dirty/mask/union |
|---|---:|---:|---:|---|
| ordinary |512|161851907|161851258|0/0/0/0/0|
| batch165 |512|161870038|161869323|0/0/0/0/0|
| dense |144|45522196|45521998|68/37/0/0/68|
| zero |144|40461749|40461672|0/0/0/0/0|

Totals -1639 executed paid relative to recorded #354. Dense union unchanged but phase count 36->37; no assertion of identical error lanes against #354. Fresh HMR replay of same inputs: ordinary 0 errors (161859701 paid), batch165 0 (161879670), dense 68/42/0/0/68 (45511380), zero 0 (40451456). Native KickMix 1.0.0 replay of final serialized tape in 49 semantics-preserving chunks with a shared simulator: 16 zero, 8 ordinary, 8 batch165 including lane381; all four error categories zero, 10118959 executed paid. This is not official 102400/private salt. Lean local laws and strict CI registered, await actual CI conclusion.

#357 and #360 overlap the #358 gauge seam; their savings cannot be added or their whole patches concatenated without fresh objective validation. #353 has no certified full dense repair, #351 lacks dynamic physical splice, #352/360 separate residual kernel lacks full seam; not silently counted or installed. The 68 dense restoration errors remain, as the upstream collision cannot be repaired by a downstream chart/hash alone. Chemistry/invsqrt unchanged. No main merge or submission. Actual source/compiler, complete KMB and receipts in accompanying conversation artifacts.
