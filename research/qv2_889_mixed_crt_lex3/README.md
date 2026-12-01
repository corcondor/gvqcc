# Research only — exact QV2 889Q #556 parent

Parent KMB sha256 `56098debbd019238f933c75b7c475a962fbcc77cd39428510a2f0f2e2ae896ef`; candidate KMB sha256 `facd0e856ce2080aced4a93ee69c91575220fe9131d405d6c0108ec9a86d8d79`.

225 three-wire islands: 36 -> 6 operations each; 3 CCX unchanged, 6 distinct local certificates. Independent whole-circuit coupled simulation (1024 self-generated mixed inputs, not official sampler): all raw quantum outputs, public masks and phase differences zero. Identical paid counts 341225225 each, mean 333227.7587890625. Not correctness against a reference decoder: inherits parent errors. Native KickMix and official score not measured in this session. Full candidate 889Q, 58406465 ops, CCX 324829, CCZ 8003, CSWAP 840, HMR 65290, static paid 333672. This is not a score improvement or a submission.

Separately implemented and independently tested mixed-degree CRT joint value/derivative accumulator: 297 -> 252 (prior) -> 234 (GF16) -> 219 CCX (GF4), 144 local wires, no additional work wires or HMR, 29673 operations. GF4 uses 5 rational points, 6 quadratic and 10 cubic places. 2304 basis pairs + 4096 random input pairs with dirty accumulators, 4096 random phase-adjoint checks, all zero differences. This is a standalone local kernel, not yet mapped into the actual in-place 889Q architecture. Its current 48 output accumulation wires cannot be assumed free at the 865-live terminal stage. Do not count its CCX savings towards the complete KMB.

Upstream QV2 Apache-2.0 LICENSE/NOTICE retained in the separate full binary/reproduction archive. No merge or submission. Lean file verifies six finite local permutation identities; it does not certify the full integration or decoder.
