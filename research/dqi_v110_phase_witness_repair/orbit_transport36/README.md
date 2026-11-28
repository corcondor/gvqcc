# Fixed-orbit + cubic guard, whole DQI research tape

Integrated the fixed invariant selector and six phase muxes of [#370](https://github.com/corcondor/gvqcc/pull/370) with the exact cubic transport and 36-bit systematic Toeplitz phase guard of [#371](https://github.com/corcondor/gvqcc/pull/371). Recompiled the zero-input phase shadow from the actual #370 KMB, rather than copying it or summing savings from overlapping selectors. The physical parent was rebuilt and verified against SHA256 7796e1d0321d4dc00bf4fd54b7c6fc9c0e753052d4a99e393487383e991c9948. Original adopted raw SHA256 is 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.

New raw SHA256 9a55c854a3761b44a7a652a68ec7bbbbce860a821f008c525128f15ef162aa9d.
900Q, 317,992 static paid, 496,047,938 instructions: 97,897,351 fewer instructions than #371 cubic, at the same static paid, but more paid at execution than either adopted or #371.

| matched panel | shots | adopted paid (recorded #371 baseline) | #370 fixed replay | new replay | new union |
|---|---:|---:|---:|---:|---:|
| ordinary |512|161837651|161837640|161846616|0|
| dense |144|45518308|45518308|45520756|68|
| zero |144|40458077|40458077|40460389|0|
| batch165 |512|161856322|161856311|161864947|0|

Same 1312 input/HMR fixtures. Values, scratch and public mask identical in the paired C++ comparison; no new union failures. Dense still has 68 restoration, 36 phase, 68 union. Zero phase 68 -> 0. Paid +22,350 across the four panels, +17.509765625 mean on ordinary vs adopted baseline. Paid +638 total on ordinary compared with #371 cubic. Scope-safe KickMix 1.0.0 replays all operations in 38 and 42 chunks: 16 zero/8 ordinary/8 batch165 with original archived witness. Zero phase 9 -> 0; no other errors; total paid 10,118,074 -> 10,118,652. These are diagnostic runs, not the 102,400-shot official verifier, not an adopted candidate or submission. The 36-bit guard is probabilistic away from the exact cubic recurrence subspace under the independent uniform HMR assumption.

Lean 4.35.0 passed four local contract statements and the axiom allowlist: [strict CI](https://github.com/corcondor/gvqcc/actions/runs/46198956744). This does not prove entire KMB equivalence or a probabilistic error bound. #368's width loan lacks an admitted physical seam and #364's local randomized residual needs a physical seam, so neither is installed or counted. The observed dense errors are not certified to follow the cubic annihilator.

Reproduction: unpack the PR #370 source archive to cd370, #371 source archive to cd371 (neighbors of this directory), and run reproduce.sh with the official adopted raw KMB zstd archive as its only argument. The script only deletes its own temporary decompression and mux outputs. Native verification uses the supplied SDK source/fixture archive from #369 at trans; generate segment indices using segindex.cpp and use sdk.py. No KMB binaries or test fixtures are published here.
