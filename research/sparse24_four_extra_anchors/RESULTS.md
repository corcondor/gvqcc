# Sparse24 four additional fixed anchors (research only)

Base commit e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43. Recovered the adopted raw KMB and PR381 full regeneration archive from the conversation library. Regenerated actual complete Sparse24 and verified raw SHA256 d95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6, 900Q, 317980 static paid, 597209797 ops.

1. Remove 36864 repeated 34-op threshold increments after accepted gauge updates, leaving the original initial margin of 2. After the first acceptance, the stored threshold equals the current best regular support count, so strictly better candidates can replace it. Physical result 595956421 ops, unchanged paid and ordinary512 replay.
2. Append fixed additional design-seeded anchor row indices 2251,2103,2987,2497 (next four in the original PR381 mt19937 shuffle, seed 20261129), just before the original private register clearing sequence, in scope 692730. Use exact slope histogram in physical dual-field coordinates. No verifier fixture used in synthesis. No HMR/quantum gate changes or ghost-width change.
3. Conservative product witness scan inspired by #388 found zero further admissible static CCX or CCZ replacements on this tape; do not count a static saving.

Final actual whole KMB: 900Q, B=846959, 645535807 ops, 317980 static paid (CCX311054, CCZ6818, CSWAP108), raw SHA256 9beac8f108a1f9f533451708f2d424f07dff1f185da91ce5f51d810733351ea9. No claim that this beats PR385 or the adopted candidate.

| panel | shots | old/new executed paid | old/new CCX | old/new CCZ | new restoration/phase/dirty/mask/union |
|---|---:|---:|---:|---:|---|
| ordinary | 512 | 161843074 / 161843008 | 158321521 / 158321461 | 3466257 / 3466251 | 0/0/0/0/0 |
| dense | 144 | 45519793 / 45519793 | 44529426 / 44529426 | 974815 / 974815 | 68/36/0/0/68 |
| zero | 144 | 40459540 / 40459540 | 39579209 / 39579209 | 866507 / 866507 | 0/0/0/0/0 |
| batch165 | 512 | 161861569 / 161861470 | 158339883 / 158339793 | 3466390 / 3466381 | 0/0/0/0/0 |
| total | 1312 | 409683976 / 409683811 | 400770039 / 400769889 | -15 aggregate | 68/36/0/0/68 |

All four paired C++ bit-parallel whole-tape replays: exact serialized final syndrome and phase vectors match on all 1312 lanes. Ancilla and public mask errors zero. 150 CCX + 15 CCZ saved. Ordinary mean paid 316099.75390625 -> 316099.625. Actual independent serialized C++ interpreter replay, NOT new official SDK verification. Native KickMix 1.0.0 is unavailable in the current environment; no new Lean run, 102400 shots, submission or leaderboard result. Existing dense failures remain. Static paid/CCX unchanged and instructions increased by 48326010 relative to base. #385's more extensive anchors already report a stronger same-seed 2048-shot result; this is a separate small candidate, not a new best.

Source and paired fixtures/receipts supplied in conversation. Preserve main, adopted, and all concurrent candidates.
