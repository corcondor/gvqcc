# QV2 m4 889Q: field-coordinate rotation, prefix state reuse

Research only; parent #662. No adoption, submission, or merge.

## Physical candidates

| Candidate | SHA256 (raw KMB) | Q | ops | static paid | native mean paid, paired 4096 |
|---|---|---:|---:|---:|---:|
| #662 | 917ad451641c4d84b40a5c58faa23941a9eb9160ac0f1f9e0c2defd3a3add087 | 889 | 85491660 | 333648 | 332942.8322753906 |
| joint mode/cache | 3dedb55e3c778a0bd5fb3673d261593759358b6f09923c616a9db4b5bb70419a | 889 | 99535270 | 333648 | 332942.67626953125 |
| rotation | d02a556c2255ed1e0c6bcc99316e914a02d268a02040f77116783765143d8069 | 889 | 154781135 | 333648 | 332939.2224121094 |
| compact rotation | b90f4b9cd373ebabc15be055a0974d5a5fc18d0fa6f50dc5e4b178dda3e63692 | 889 | 128482522 | 333648 | 332939.2224121094 |

The final candidate uses an in-circuit public E-mask-only selection between evaluation-coordinate rotations 0 and 127, with field multiplication of raw syndrome word S_j by 2^((j+1)*127 mod 4095) over the polynomial 0x1053, simultaneous cyclic E permutation, and inverse transforms at exit. Score is 11 times zero-mask cell count plus selected cache pivots; whole-circuit paid monotonicity for every input is not proved. 70*4096=286720 exhaustive word-level linear-transform checks executed in the compiler. The final version reuses the selected preview state and XOR-accumulates the 2966 original conditional diagonal Z actions into classical phase debts, removing 26298613 operations from the initial rotation version without changing the native panel statistics. Additional classical memory: 229563 -> 457201 bits relative to #662.

## Verification

Native KickMix 1.0.0, same 4096 synthetic source-distribution inputs and seeds as #662: 14786 total executed paid reduction; all 16 panels improve, zero value/scratch/phase/public-mask errors. Final candidate independently rerun, every panel statistic exactly matches the initial rotation. Broad-weight 1024 diagnostic: 332942.451171875 -> 332939.0439453125 paid; both parent and rotation have the same 108 inherited restore failures, with 19 raw quantum and 21 raw phase differences confined to shared failed inputs; public mask differences zero. The compact rotation has zero raw output differences from the initial rotation on these 1024 shots. Strict all-input equivalence is NOT established. Official 102400*2, official score, reaction depth and official costs not measured. 42990862 more operations than #662. Bounded exact Boolean ANF scanner on #662 admitted no removal; no savings from that failed attempt are counted.

Local Lean identities cover coordinate inverse/phase pairing, scalar factoring, diagonal phase debt, and a conditional cost inequality. This is not a formal proof of the full physical circuit or of the score model.

## Reproduction artifacts (delivered with the experiment, not stored in this Git repository)

- GVQCC_QV2_889Q_ROTATION_COMPACT_RESEARCH.kmb.zst (SHA256 6f6e2cad97e001852837c944c86dcd2e94d9bbbbc13fdb13d26cc6b6a8561ed2).
- GVQCC_QV2_889Q_ROTATION_COMPACT_REPRODUCTION.zip (SHA256 b36069d7146dbcf5dd4d65c1e5fc90185f14cf5de5bb6029978776a666410e5d): exact C++ compiler, plan, test fixtures, commands, logs, source/notice and exploration. Input parent KMB required and hash-pinned. Run ./reproduce.sh with decompressed #662 KMB and Python runtime with kickmix 1.0.0/numpy 2.2.6.

Source distribution fixture SHA256 e77a299c361e570d223e3ffa594ba6365e22aec319eac060b50b81aa5c0e6fc7, expected-phase SHA256 30ba3e56fb98b84971b8c5be72e696aaa12bcadec5b549a574a7b9bab78df305. Upstream Apache-2.0 notices included in the archive.
