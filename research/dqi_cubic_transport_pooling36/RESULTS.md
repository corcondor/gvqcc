# Cubic transport and reachable pooling, research only

Actual complete 900Q KMB regenerated from #366 pooled GF(8) selector (raw SHA256 6e725dfb6101a210facd5959077d35ea4af7b3ec2466c6e3e7009641aa105e07) using the #356 zero-shadow compiler, 36-bit systematic Toeplitz phase guard, and a new sparse cubic chart inspired by #369. This is a reconstruction, NOT a byte-identical splice of #361/#369 (their raw source archives were unavailable). All numbers below are new full independent C++ replays against adopted Gray128 SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.

Quadratic dense chart fusion: 317992 paid, 593947127 operations, SHA256 49c4f6fb198897e51be37c9ae97dfe145d78e9ec54fc2e2659e32a5fbd2fa673.
Cubic sparse chart fusion: 317992 paid, 593945289 operations, SHA256 4b4514afafa0d04474937d16e5c13eb070174f1acc45ad66299aaeaf4e233560; zstd SHA256 662f3ef4c4cfde7e836da84b9f8fed14364c7711845acafb947b5755dda36259.

Over GF4096 (modulus 0x1053), let G=X^2+1301X+2602. Descending in-place G(E) transport preserves the first two words and computes quadratic residuals in words 2..69. Descending first difference of those residuals preserves their initial word and computes (E+1)G(E) residuals in words 3..69. Reverse the elementary CX gates for inverse. This gives 36 exact chart dimensions for ker((E+1)G(E)), containing the 24-dimensional original quadratic family. The first three output words are an invertible triangular transform of the three initial words. CX per direction: 68*(60+61)+67*12=9032, versus 9951 of the original dense chart. 840 inverse and polynomial basis checks, 36 ghost basis checks, 1024 random inverse/cubic checks passed.

Systematic Toeplitz 36x804, 839 fresh independent clean HMR outcomes, 34 CCX AND chain and HMR repayment. Nonzero pure cubic chart points are detected exactly; for a fixed point with nonzero residual the conditional false-positive probability is <=2^-36. The source uses a specific cubic polynomial, NOT a claim that all observed dense failures have this annihilator. Cannot repair upstream information loss.

Paired C++ replay for BOTH chart variants, same 1312 fixtures and original seeds:
| panel | shots | before paid | after paid | before union | after union | after restoration/phase/dirty/mask |
|---|---:|---:|---:|---:|---:|---|
| ordinary |512|161837651|161845978|0|0|0/0/0/0|
| dense |144|45518308|45520580|70|68|68/34/0/0|
| zero |144|40458077|40460301|68|0|0/0/0/0|
| batch165 |512|161856322|161864441|0|0|0/0/0/0|

Total paid INCREASE +20942, ordinary mean +16.263671875, no new union failures, 70 former union failures repaired. Static -2 relative to unrepaired parent; -38 vs #361 (different projection and confidence); -30 vs #369 (different chart/confidence). This is NOT a score improvement. No new native KickMix or official validation. Prior phase/mask/syndrome replay is not an operator-level proof. #362 duplicates the six pooling sites; #363/#365 gauge overlap; #364 and #368 have no admitted physical seam in this full tape. #369 repeated-root quartic family is not exactly covered by this 36-dimensional chart. Do not merge or submit.

Full raw KMB, compressed binary, actual compiler, previous pooling/gauge compiler, fixed fixtures, receipts and reproduction instructions supplied as conversation artifacts. Lean source here formalizes local identities only; CI status must be independently checked.
