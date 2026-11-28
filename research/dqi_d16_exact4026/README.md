# D16: exact 4026-guard objective and compact pre-loss phase

Research only; two independent complete 900Q experiments, not a submission.

## Exact classical guard objective

Parent adopted SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0 (317994 static paid, 437614889 instructions). Independent classical SSA extraction: 5646465 nodes, 4026 gauge-tainted paid guards each with weight 11. 4025 regular field zero tests plus one special guard (11 Boolean AND nodes, 23 affine leaves, lambda only). Candidate acceptance uses exact J=number of regular zeros + 1-special_active, hence guard cost 11*(4026-J). Keep nonzero mu. This is a strict cost admission criterion, NOT a universal phase-equivalence criterion.

Fixed invariant orbit + exact special guard gives the same sampled costs as #365, with extra classical overhead: reject. Eight anchor search uses fixed indices 3187,3110,1655,599,2741,3191,337,3527. No panel-based synthesis. On the D16 #365 intermediate (six 8->6 CCZ blocks) the resulting complete KMB has Q900, B845365, static paid 317982, 561774928 instructions, SHA256 037a4df0a826466a48c2b277e98829a08b68d5dcd08dd52aa4524c178d28ba0e.

Full independent bit-parallel C++ paired replay (same fixtures/seeds):
| panel | n | adopted paid | new paid | adopted/new union |
|---|---:|---:|---:|---:|
| ordinary |512|161837651|161836826|0/0|
| batch165 |512|161856322|161855618|0/0|
| dense |144|45518308|45518077|70/70|
| zero |144|40458077|40458000|68/68|

Total saving 1837; 145 cheaper lanes; none increased. All data and mask outputs unchanged. Four dense phase bits changed, absolute dense phase errors still 38. #360 separately saves 1848 on the same panel, so not superior in mean paid. #363 reports still larger savings; do not stack gains. Additional 124160039 classical/other instructions vs adopted. No official score/private salt or new whole-tape KickMix run. Do not adopt.

## Pre-loss repair: separate diagnostic

The 48-dimensional #367 phase space is ALREADY on the singular chart. Reusing its defining B constraint cannot halve the dimension. Independent audit of the preceding 155572 instructions gives augmented B rank 25 (no affine shortcut certified). Restoring the ten CX shift before vs after the consuming interval leaves all 24 phase coefficients identical. All 24 changed-output directions are absent from the original poststate span. This excludes that simple late-repair strategy, not all possible repairs.

The normalized 24 cross-block matrices span a field: rank24, 576/576 products commute and stay in the span; generator index12; irreducible polynomial 0x1d4bded. For each nonzero measurement mask, its cross-block matrix is invertible. Thus the 48-coordinate alternating form has rank48. In the independent-coordinate diagonal affine-frame CCZ synthesis model, contracting in the flag coordinate gives rank48, requiring >=24 CCZ. This is not a lower bound for arbitrary reversible/measurement-assisted circuits, and physical flag reachability must be respected. Prior phase-field certificate was independently inspected; exact code and receipt in source archive.

Compact pre-loss compiler: exact affine frame, 588 frame CX, 642 distinct coefficient masks, six 4-bit subset parity banks, uncompute; skip 24 CCZ when measurement mask is zero; direct conditional CCZ for ternary HMR return. 42578 -> 9684 added instructions (-32894); static local paid unchanged 158. Full diagnostic 437624573 instructions, 318053 static paid, SHA256 c77f8fc0c4e7f6ba176591e9d3c2e66e27fc433bc2008ae8e370dc03e0f405e7. 512 local paired exact data/phase checks (256 singular, zero/basis/random original outcomes) all agree; prescribed outcomes only for local algebraic test. Full C++ replay with real simulated coins gives ordinary/batch165/dense/zero paid 161864810/161883482/45525940/40464846, union 0/0/70/68. This is +28 paid across panels versus grouped-front alone (different extra HMR streams), still worse than adopted. No new error repair. NOT spliced into scoring candidate.

## Formal and native verification scope

Lean local Boolean/counting statements, and a native KickMix 1.0.0 test of the normalized GF(2^24) model and HMR return, not a formal proof of physical full tape. CI results must be checked; no local Lean or KickMix executable. Full physical compiler, exact certificates, source hashes and paired receipts supplied separately. No merge/submission.
