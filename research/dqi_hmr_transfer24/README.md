# 900Q DQI: measurement-target transport, 24 paid/shot saved (NOT ADOPTED)

2026-12-07 JST. Research evidence on the exact 316k lineage, not a competitive replacement or submission. Original DQI builder Syed Asad Ali; preserve Apache-2.0 LICENSE.txt and NOTICE.

## Pinned binary and resources

| metric | parent | child |
|---|---:|---:|
| SHA-256 | fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb | 351cad52fa53ee770ee4d2aa5c59fbe072d621fe34856a0df0825f5a0167db23 |
| Q / B | 900 / 694204 | 900 / 694204 |
| operations | 159078348 | 159078264 |
| static paid | 318485 | 318461 |
| fresh 512 mean paid | 315807.35546875 | 315783.35546875 |
| stress 512 mean paid | 315854.763671875 | 315830.763671875 |

Native KickMix 1.0.0 archived matched measurements: 8 batches of 128, 3072 fewer executed CCX in each batch, total 24576 across 1024 matched shots. HMR and CCZ unchanged, CSWAP unchanged in fresh panel. All raw output/phase hashes match across both panels; all classical bit hashes match in fresh panel only. Fresh weight35 384/384 clean; mixed-weight group 69/128 union failures inherited; stress group 176/512 inherited union failures (170 value, 77 phase with overlap); NOT an error repair. These are synthetic tests, not official samples. Earlier lazy_clip12 shares the parent and its saving is included in 24, so only 12 incremental versus that experiment. Neither #659/#660 nor newest 315072 or 4-chart parent has been combined. No extrapolation to their paid.

The replacement deletes two 12-CCX layers, rewrites 12 measured targets with same measurement IDs, and retains the 646-op middle Clifford/CCX transport. It removes 84 total operations with no extra qubits. Exact operation patterns are asserted by the generator; only use on pinned parent. Local conditional Boolean identity exhaustively checked (24 admissible cases), 24-wire linear transport identity checked exactly (42 CCX target Z). Prefix assumptions were probed on saved stress fixtures, not proved for all raw-S or all histories.

## Reproduce

Obtain the exact parent KMB from owner handoff, not a similar donor. No raw KMBs, input samples or personal data in Git. Archived companion ZIP SHA-256 1b4a3e2871d9d5ef2cefc5597200c117caba44e5bc029a7773cbfe322e5a548e (GVQCC_DQI_HMR_TRANSFER_24_RESEARCH_NOT_ADOPTED.zip, supplied privately in conversation). Parent and child SHA-256 rechecked at recording time.

Linux C++20:
```sh
sha256sum parent.kmb
g++ -O3 -std=c++20 hmr_swap.cpp -o hmr_swap
./hmr_swap parent.kmb hmr_swap.kmb
sha256sum hmr_swap.kmb
python3 extract_registers.py parent.kmb
g++ -O3 -std=c++20 inspect_region.cpp -o inspect_region
./inspect_region 142458896 142459650 > region.txt
python3 check_identity.py
python3 boundary_check.py
```

Python 3.13, NumPy and kickmix==1.0.0 (see #182 wheelhouse). Run fresh_paired.py separately on both KMBs using exact same qid.bin/bid.bin; compare receipts. extract_registers.py regenerates the original maps byte-for-byte from parent and avoids committing binary maps. Stress fixtures stress.q/b/p are from prior lazy_clip12 research archive (not committed); hmr_native.py accepts those same fixtures, hmr_probe.cpp checks original boundary predicates in 64-shot packed lanes. Paired evidence summary and per-batch hashes in receipts.json; archived raw JSON/logs in companion ZIP. No claim that archived stress fixtures are included here. Check HmrTransfer.lean using Lean 4.35.0; local statement only, CI status not yet claimed. See RESEARCH_NOTE_JA.md for hypotheses, rejected routes, and admission criteria.

No adoption, merge, release, external submission or paid compute initiated.
