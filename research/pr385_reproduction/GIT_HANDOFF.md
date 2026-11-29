# PR385 Exact30 source-only transfer

Original source archive: `GVQCC_PR385_Exact_Reproduction_Receipts.zip` (SHA-256 `b043e828ef49bbcef3859e4b62f05dd265895bbf9c886c2ec288311cfde02f4c`). Of 16 members, all 15 text sources, reproduction instructions and aggregate logs are copied byte-for-byte. The sole per-lane binary result `ordinary_exact30.bin` is deliberately excluded. No KMB, raw fixtures, personal information or generated binary is included in this directory. The original README and experimental sources are retained unmodified.

Run `sha256sum -c SHA256SUMS` in this directory. The PR381 predecessor sources and all 10 physical patches are available at immutable commit `2bc58f851a5e74517058f8784d2fd0f0b504ab3e` under `research/pr381_reproduction` (see [GIT_HANDOFF.md](https://github.com/corcondor/gvqcc/blob/2bc58f851a5e74517058f8784d2fd0f0b504ab3e/research/pr381_reproduction/GIT_HANDOFF.md)). Follow its source unpacking/verification and REPRODUCE.md through orbit8.kmb only, after supplying the adopted raw base locally.

## Adopted base provenance

Previously delivered artifact: `GVQCC_Gray128_Reciprocal_ADOPTED_CANDIDATE.kmb.zst` (266368755 bytes). It was retrieved from the existing conversation Library, and the compressed and decompressed-stream SHA-256 were independently checked during this source transfer:

- compressed: `261dd433f2ae7f6ee34f9c9e2dba6cb177ce8d27dbcfa802e4a5305d9138847a`
- raw: `429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0`

Acquisition is through the existing authorized artifact, not a confirmed public GitHub download. Do not reconstruct the baseline from an approximate KMB. The adopted base is not uploaded in this transfer. [PR385 original evidence](https://github.com/corcondor/gvqcc/blob/459c9901380610b318d05a24971e3e16a78f0d26/research/dqi_sparse24_global30/RESULTS.md) independently pins the same raw SHA.

## Generation after the PR381 predecessor

From the working directory containing `orbit8.kmb`, put this directory's original source files alongside it. Then:
```sh
g++ -O3 -std=c++17 hybrid_sparse24.cpp -o hybrid_sparse24
./hybrid_sparse24 orbit8.kmb joint24.kmb
echo 'd95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6  joint24.kmb' | sha256sum -c
g++ -O3 -std=c++17 final_reserve.cpp -o final_reserve
./final_reserve joint24.kmb joint24_reserve.kmb
g++ -O3 -std=c++17 reconstruct30_row.cpp -o reconstruct30
./reconstruct30 joint24_reserve.kmb coeff.txt exact30_pre.kmb 22
echo '04b659c5f9a252493903054954e38d4b38ea6c4ae1682c64bb26d9d123460fee  exact30_pre.kmb' | sha256sum -c
g++ -O3 -std=c++17 shadow_dce_fast.cpp -o shadow_dce
./shadow_dce exact30_pre.kmb exact30.kmb
echo '9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9  exact30.kmb' | sha256sum -c
```

The row-index order of the 22 additional subfield anchors is essential. The original `hybrid_sparse24.cpp` contains a stale inherited comment claiming a 2^-32 bound; the actual width constant is 24, so the conditional bound for fixed nonzero output with fresh independent HMR is 2^-24. Source preserved for hash identity; no new correctness claim.

The original `ordinary_exact30.log` is a prior 512-shot independent C++ aggregate, not an SDK rerun. The optional `audit_ccx.cpp` needs an independently supplied matching fixture and AVX512 VPOPCNTDQ-capable CPU. `guard_anf_direct.cpp`/`guard_anf_fast.log` are experimental; the scan timed out at 700 million operations with zero observed changes. `profile.cpp`/`profile.log` are diagnostics, not generators. No new complete-circuit generation, KickMix, Lean, submission, merge or score experiment was performed in this source-only transfer.
