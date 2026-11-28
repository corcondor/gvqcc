# Exact paid-guard geometric selector — research only

Parent: user-adopted Gray128-Reciprocal, raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. 900Q, 317994 static paid, 437614889 instructions. Not the distinct #342 parent or its 1024-shot panel.

At instruction 391392924, a complete classical SSA extraction finds 4026 gauge-dependent guards of weight 11 (44286 paid instructions). 4025 are 12-bit affine zero tests, all with zero HMR coefficient rank; the remaining special predicate is handled by an exact 56-node Boolean skeleton with 23 affine leaves. 4024 invertible lambda matrices normalize to distinct multiplication slopes in a common trace-dual basis of GF(4096), modulus 0x1053. The other affine guard is mu-only. The regular zero predicate is r_i + dl + c_i*dm = 0; pair intersection dm=(r_i+r_j)/(c_i+c_j), dl=r_i+c_i*dm. This connects finite affine geometry with maximum agreement with degree-one Reed-Solomon evaluations. Use 32 fixed anchors, 512 fixed pair partners each, top four multiplicities per anchor; candidate selection is serialized classical logic, independent of replay fixtures. Check all 4026 guards for every candidate. Keep old gauge unless strict improvement and resulting mu nonzero.

Candidate raw SHA256 5b2a4ab674b8eeb2191519e0c31e59110e70cd5c91b0cb1a912ba4dfd6d32048; zstd SHA256 d015a27e1b8fc543861b20b86d3b5bb25837dc55cc885e1725eda215f9033eaf. 900Q, 317994 static paid, 501036530 instructions, 951265 classical bits. Inserted 63421641 classical instructions, +155582 bits. No host-based selection on verifier data.

Paired independent C++ full serialized circuit replay (same fixture and RNG on each pair):

| panel | n | before executed paid | after | before/new union failures | increased lanes |
|---|---:|---:|---:|---:|---:|
| ordinary |512|161837651|161837321|0/0|0|
| dense |144|45518308|45518253|70/70|0|
| zero |144|40458077|40458022|68/68|0|
| batch165 |512|161856322|161855970|0/0|0|

61 lower-cost lanes, total -792 executed paid, no new union failures. Dense phase faults 38->37; one phase output changed on an already failing lane. All sampled values unchanged. Dirty ancilla and public mask errors zero. Extended CCX transport scan: 310833 unconditional CCX, 7206393 crossing steps, no accepted rewrite. CCZ pooling: 6686 CCZ, 5287 crossings, 265 scope exits, no accepted pair. No optimality claim.

Actual candidate and source archive (GVQCC_D08_D09_exact_guard_cost_sources_receipts.zip, including C++ serializer, guard DAG, field-matrix audit, paired input/output files) supplied separately in conversation. This PR records evidence and theory; large binaries are not committed. New full-circuit native SDK, 102400-shot official verification, and whole-domain equivalence are NOT established. Existing dense/zero failures remain. New cost reduction is not a splice of #351; do not double-count local GCD reductions. No official score claim, no submission or merge. Parent remains intact.
