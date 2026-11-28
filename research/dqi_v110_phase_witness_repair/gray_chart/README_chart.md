# Exact chart CNOT reduction on complete #361 (research)

This replaces only the two exact recurrence-linear chart blocks in #361. Logical basis is 70 little-endian 12-bit words. All 840 rows of the full symbolic binary transform were checked, including identity on the 24 parity source bits. The pinned generator maps these checks to physical wire aliases using its S-register header; no qubits are added, and no HMR, phase, selector, guard or paid operation changes.

- 9,951 -> 3,191 CNOTs in each direction, 13,520 instructions removed from the serialized complete 900Q tape: 581,854,676 -> 581,841,156.
- #358 source KMB SHA256: c474b570de24e93cfcf7071f858e0cd8890a01195ab45aff5ae7f8cee0679932.
- #361 original raw: 82788dc9dc99c2e4ab62e08d44dce1879f4fe89abb1f0a5555c1565ef2085146.
- New raw: f58a32039df786d2b7052975ed654700e178226df09ffa61ce852fafe157102a.
- Static paid is unchanged at 318,030, still +36 vs adopted 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. Ordinary matched mean remains 316,115.73828125, +26.576171875 vs adopted. No score improvement, no submission.
- Complete serialized replay, same original HMR and new coins on the original four groups (1,312 shots), exactly matches the #361 aggregate paid and all output counters. Dense 144 still has 68 restoration and 37 phase errors with total 68 union errors.
- KickMix 1.0.0: complete tape, 49 boundary-safe chunks in same simulator, same 32 cases as original SDK receipt (16 zero, 8 ordinary, 8 batch165 incl. lane381), all four counters zero and total 10,118,959 executed paid, exactly as previously recorded.
- The six #362 mux rewrites overlap all six of #358's conditional cubic contraction regions, so do not add their savings to this tape.

Reproduce in the unpacked #361 source archive: run `python3 opt_chart.py` from the archive's source root to emit `chart_gates.inc`; run `python3 rewrite_generator.py fusion/fuse_shadow56_chart.cpp fusion/graychart.cpp`; use the original build flags `g++ -O3 -std=gnu++17 -Ihashsrc fusion/graychart.cpp -o fusion/graychart`, then compile with the pinned #358 source KMB. Rebuild SDK segmentation for the new length. This directory contains no raw KMB, fixtures, or private data. See [#361](https://github.com/corcondor/gvqcc/pull/361) for original source archive and build.
