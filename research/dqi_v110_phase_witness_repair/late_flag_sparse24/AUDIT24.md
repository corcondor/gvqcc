# Later zero flag and quadratic sparse24 full integration (research only)

Reviewed #375–#382 and related conversation receipts. No official score or submission. The adopted original is pinned to raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.

## Later flag location, still not a standalone repair

On the adopted full tape, scan every gate boundary after the q548 HMR at op 422116711. Observe the Boolean zero predicate on a sample of 32 paired histories per seed: zero versus legal nonzero (16 adversarial weight-35 inputs with their first 34 moments zero, and 16 varying-weight inputs). Double-check both single qubits and pair XORs, up to a constant. The latest matching sampled wire is q412 just before its HMR at op 429963926, about 7.85M ops later than q548; no single or pair observable matches on a later boundary in any of four seeded panels. This is sample support, not a symbolic q412 domain theorem. Numbering zero-based in the adopted tape.

A stronger late-phase challenge holds the same input, public masks and identical measurement prefix through the gate before q412 HMR; it compares random suffix outcomes with zero suffix outcomes on an all-zero diagnostic. The final phase differs in 11, 16, 19, and 17 of the 32 pairs under four seeds. Thus a correction depending only on earlier information cannot always fix it before q412 is measured, regardless of whether that flag is exact. This is a diagnostic variation of outcome histories, not a modification of physical sampling in any candidate. The independently verified Lean local obstruction is [here](https://github.com/corcondor/gvqcc/actions/runs/46202080671); no whole-tape formal proof.

## Full 900Q #381 sparse chart with minimal-width systematic projection on its exact quadratic subspace

Keep actual #372 mux+adjoints, #381 selector constraints, original shadow and physical descending GF(4096) recurrence map. Change only the Toeplitz projection branch from 32 to 24 bits. On the covered quadratic recurrence subspace the 24 retained bits are exact; since the remaining bits are zero, the Toeplitz term vanishes. Other nonzero inputs have conditional collision bound 2^-24, not #381's 2^-32. At most 0.6104% added collision probability by the union bound over 102400 tests with one eligible check per test under independent uniform HMR, not a predicted failure rate. A projection below 24 bits cannot be injective on the 24-dimensional exact chart. This does not protect all cubic/quartic ghost families exactly.

New raw SHA256 d95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6, 900Q, 317980 paid, 597209797 ops. Compared with #381: -8 static paid, -12592 ops. Same 1312 complete bit-parallel replays:

| panel | shots | #381 executed paid | new executed paid | new value / phase / dirty / mask / union |
|---|---:|---:|---:|---|
| ordinary |512|161845186|161843074|0/0/0/0/0|
| dense |144|45520369|45519793|68/36/0/0/68|
| zero |144|40460084|40459540|0/0/0/0/0|
| batch165 |512|161863601|161861569|0/0/0/0/0|

-5264 total executed paid, ordinary mean 316103.87890625 -> 316099.75390625 versus #381, but adopted same ordinary panel still cheaper at 316089.162109375. Four error counters agree with archived #381 aggregate, not a claim of per-lane equivalence. Independent complete KickMix 1.0.0, 50 safe splits in one simulator, same 32 inputs (zero16, ordinary8, captured8): zero in all four classes, total paid 10118437 versus 10118573 in #381 receipt. Dense restoration not repaired.

Reproduce with #381 archive build instructions up to orbit8.kmb. Use make_sparse24.py for the only generator change, then generate joint24.kmb. Use original #381 C++ verification fixtures and verify_split.py for SDK. The later-flag C++ tools use the #378 archive's native.hpp and adopted raw, not #381. No raw KMB or private input fixtures are published in this directory.

Official-source sampling/evaluation on the same fixed seed 20261129 and 2048
shots (8 x 256) as #381: all four errors zero, including official value
and phase counters. Mean paid 316102.421875 -> 316098.515625, -8000 total.
With identical sample size/error overhead, the local DQI cost computed by
the official-source formula drops 1922301985024.9307 -> 1922278230091.057
on this panel only. Not the official standard 102400-shot run, no leaderboard
comparison or user-selected official score.
