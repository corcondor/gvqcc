# QV2 m4 889Q — joint mode tie choice and planner reuse (research only)

Exact #662 parent: `917ad451641c4d84b40a5c58faa23941a9eb9160ac0f1f9e0c2defd3a3add087`. Final raw candidate: `c9cbb145d3c696af6aa82bf0ca944990676345f86e1c3d1e8e58efb35fd30109`. 889Q, 102952206 operations, 254707 classical bits, 333648 static paid. No official evaluation, adoption or submission.

## Measured

Native KickMix 1.0.0, same 4096 inputs and measurement seeds, independent implementation of published input distribution:

| Variant | Mean executed paid | Instructions |
| --- | ---: | ---: |
| #662 | 332942.8322753906 | 85491660 |
| Two tied labels | 332942.67626953125 | 99535270 |
| Four tied labels | 332942.5869140625 | 109587183 |
| Four tied labels + planner reuse | 332942.5869140625 | 102952206 |

Zero value, scratch, phase and mask errors on all 4096. Reuse was run separately with identical inputs and seeds. Independent 2048-input comparison: #662 332942.30859375 -> reuse 332942.06787109375, zero absolute errors and raw differences. Broad-weight diagnostic 1024: #662 332942.451171875 -> reuse 332942.21875; same 108 restoration failures, 8 scratch failures and 53 phase failures, all phase differences confined to shared restoration failures. No claim of general input correctness.

## Method

Retain up to four distinct equally most-frequent residual labels and choose a candidate only on strict increase in eligible cached pivot count. Maintain live interval count by event sweep. Reconstruct and compare every original operation of planner interval [41694603,48568483), length 6873880. Audit all relevant mask writes between completed shift and planner end: 85 same-word distinct-bit XOR updates, zero other writes. Such a shear preserves zero status. Save 4112 winning plan bits, reuse them at the verified planner boundary, and run original slot assignment. This removes 6634977 instructions relative to the four-label variant; still adds 17460546 relative to #662. The strict score selection invariant alone is not a full-circuit proof.

Bounded alternative searches: 119887 ANF reuse checks found no admissible paid reduction; stable-common-pair scan across 8003 CCZ found none; screened 40 fixed-order alternatives, best interval cardinality 241, not improved. These are restricted searches, not lower bounds.

## Reproduction

The supplied companion archive `GVQCC_QV2_889Q_JOINT_MASK_REUSE_REPRODUCTION.zip` (SHA256 `bdc355f1ae9dd8ebd4eebf6fbb9d5d61ecd33414b2aa8956b91c3be51159fba8`) contains the C++20 full-circuit compiler, exact plan, upstream notice and license, input generators, native comparison reports, and reproducible parent/candidate SHA checks. The circuit is supplied separately as `GVQCC_QV2_889Q_JOINT_MASK_REUSE_RESEARCH.kmb.zst` (compressed SHA256 `523b4132448b57f16f0e8534c200cc4a4b056f3d57bb113dd17901ff78021e88`). No raw circuit committed.

Lean checks elementary shear, monotonic selection, and event cardinality invariants. Not a formal verification of the entire circuit or the official score. The marginal measured gain does not justify automatic adoption with increased classical instruction count.
