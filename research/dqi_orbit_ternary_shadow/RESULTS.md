# Exact orbit + reachable ternary pooling + cubic shadow repair (research only)

Parent adopted Gray128 SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0, 900Q, 317994 paid, 437614889 ops. The previous #363 tape has raw hash 216878fef01208a320e9f19aa98e5a8e418ca114996938975884ef810619cfc1. New source-level fusion, not byte-identical #370 or #371 splice.

- At original cut 391392924, retain #363's exact guard admission, 32 partial and 8 complete anchors. Compute a single shared difference word before applying a dual-field inverse matrix. Add exact fixed-invariant orbit K=2131 as in #370, with r_i + delta_lambda + M_i^T delta_mu, delta_lambda=M_K^T delta_mu. For c_i=K the residual is constant, for all other rows its zero count is slope multiplicity. Confirm special Boolean predicate separately; keep only strict gain and nonzero resulting mu. Top four slopes are a heuristic candidate set, not a universal optimum.
- Extract actual six nine-CCZ windows, including the extra preceding CCZ, and preceding guard writes (including zero stores of 693803/804). Exhaustively propagate three arbitrary classical bits through physical guard instructions. Exactly eight reachable 13-bit patterns. Enumerate 11811 decomposable exterior 3-forms over seven binary dimensions, verify lower-degree Boolean residual and reapply original conditional affine map. Each window 9 -> 3 static CCZ. Local 6144 exact original/new instruction interpreter cases all match, paid nonincrease. On reachable masks the executed count is unchanged. Native normalized actual extracted tapes in physical_blocks.b64 and verify_native.py; CI must be checked before claiming SDK PASS.
- Separately, mirror every original quantum gate into a classical shadow initialized to the zero syndrome/ancilla basis state, using the real runtime classical scopes and HMR outcomes; snapshot inline HMR enable before measurement. At output, condition on shadow phase and apply a systematic 36x804 Toeplitz phase guard after descending (E+1)G(E) chart, G=X^2+1301X+2602 over GF4096 modulus 0x1053. 9032 CX per chart direction, 839 fresh independent clean HMR coins, 34 CCX AND ladder, measured Clifford repayment. For fixed nonzero output with nonzero residual, false positive <=2^-36 conditional on fresh independent seeds; pure ghost detected exactly. This is NOT a repair for upstream state loss. It assumes restored syndrome and clean ancilla at the guard seam. No universal error theorem.

## Actual full serialized candidates
| version | Q | static paid | ops | raw SHA256 |
|---|---:|---:|---:|---|
| orbit-ternary |900|317958|623058913|3db595c9648d6872d32e10ed474b32d95d7cbbfd45d24be81faa6d41395c5955|
| repaired |900|317992|673484328|e186accee9ae882057d2f532bfedfe74035c75dd1b6e29d02b9dcd506a12f0c6|

Zstd hashes: 2fea9aae7e075c5a00b3d5848238221d4c42cfb88e2875b112a624db93095e86 and a3ed29c6b313f3691ce43f3bbffd91c997e2202239029f75be37b9b971c1fcf9 respectively.

| paired independent C++ replay | n | adopted paid | #363 paid | orbit-ternary paid | repaired paid | #371 reported paid | union adopted/orbit/repaired |
|---|---:|---:|---:|---:|---:|---:|---|
| ordinary |512|161837651|161836738|161836727|161845703|161845978|0/0/0|
| batch165 |512|161856322|161855442|161855431|161864067|161864441|0/0/0|
| dense |144|45518308|45518132|45518132|45520580|45520580|70/70/68|
| zero |144|40458077|40457901|40457901|40460213|40460301|68/68/0|
| total |1312|409670358|409668213|409668191|409690563|409691300|138/138/68|

Unrepaired executed CCX -1970 and CCZ -197 vs adopted; -22 executed paid vs #363, 2 improved lanes and no increased lanes, all sampled syndrome and phase outputs identical vs #363. Repaired -737 aggregate paid vs reported #371 on the same panels/seeds (not a direct replay of #371 binary); dense phase 37 vs #371's 34, union same 68. Repaired +20205 paid vs unrepaired adopted. Both new candidates zero new union failures, zero dirty ancilla or public mask errors in these fixtures. High instruction count, inherited dense restoration failures, no full new KickMix or official score validation. Keep both research-only; no main merge, no submission. Local Lean obligations are not whole-circuit proof. Full KMBs and source/replay archive supplied separately.

## Native condition encoding correction
The initial C++ diagnostic files contained 108 tagged negated conditions, rejected by SDK KMB parser. Normalize each to two explicit classical instructions (initialize fresh scratch to 1; clear if original condition true) and an untagged enable; clear scratch at exit. Both full tapes now have zero tagged conditions, 217 additional instructions and unchanged paid counts. After in-place packet normalization independently replayed all four panels for both tapes; every output receipt (including per-lane paid and phase) byte-identical to earlier full receipts. New raw hashes supersede initial diagnostic hashes:
- 317958, 623059130 ops, 994331 classical bits: 3863da7a500e290b69e59c4466be2c336998c55d5ef1d98193d6326493d3273e
- 317992, 673484545 ops, 996073 classical bits: b61b6c95250edd971bc6efe055dc3cdf19eb9e9838dda3023202b4ed46041f90
Zstd hashes respectively 63146e5f7b0dd53b53dede691d1037109495fd9b35b8060f9a967715e8b9c036 and 1434389bf47aa46c4da72582bdd2f70dcf4772a79f66739762a0035ad804f974.
Lean 4.35.0 nine local declarations PASS with no axioms (run 46199986336, lean job 141149785621). Actual six normalized SDK phase blocks, 6144 paired cases PASS (run 46200282335, native job 141150700304). Full 900Q SDK replay/official score still not established; no submission or merge.
