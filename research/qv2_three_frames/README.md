# 889Q DQI with three coordinate rotations

The QV2 889Q research circuit evaluates coordinate shifts 0, 127 and 1365 using only the public masks. It retains the best predicted combination of zero cells and cache pivots, restores the coordinate frame after decoding, and reuses 4,112 winner-plan bits in the original planner. The compiler checks all 6,873,880 instructions in the replaced planner and all 85 intervening residual-mask shears. Width remains 889Q. The transformation changes the decoder's behavior on some of its inherited low-weight failures.

| Metric | PR 670 | Candidate |
|---|---:|---:|
| Instructions | 128,482,624 | 121,661,440 |
| Classical bits | 457,252 | 461,364 |
| Static paid | 333,631 | 333,631 |
| Static HMR | 65,290 | 65,290 |
| Native reaction depth | 10,872 | 10,872 |

Native KickMix 1.0.0 paired ordinary inputs, 4,096 shots, gave 332,922.2224121094 → 332,920.2370605469 paid/shot. The net 8,132 paid gates saved comprise 7,367 CCX and 765 CCZ. The candidate also executed 7,372 fewer HMRs. All 16 panels improved. A second 2,048-shot panel with independent inputs and measurements gave 332,921.92236328125 → 332,919.9970703125, all eight panels improved. Absolute value, workspace, phase and public-mask errors were zero on these panels.

The broad-weight 1,024-shot panel retains the same 108 failed restorations, including eight workspace failures. Phase errors were 58 → 59, all within shared restoration failures. Parent and child raw quantum outputs differed on eight shots, raw phase on 13, public mask on zero. The general-input restoration problem remains open.

## Rebuild

Run `./rebuild.sh /absolute/path/to/pr662.kmb /absolute/path/to/new-child.kmb` with GNU C++20, tar and coreutils. It verifies the base KMB hash, builds all transformation passes, and checks the final raw SHA-256. The physical cost comparator is PR 670. Rebuilding starts earlier at PR 662, replaces the coordinate selector, and reapplies the 17 measurement-frontier sites.

- PR 662 raw SHA-256 is `917ad451641c4d84b40a5c58faa23941a9eb9160ac0f1f9e0c2defd3a3add087`.
- PR 670 raw SHA-256 is `a833f89f27c38eebb10dd92d90e44419188727fc564b41e0462d5e17ce3cd4ec`.
- Candidate raw SHA-256 is `197f65e1c411e3505b30eefae0d347d9a28bbccac771a2ca90689b4ef4b40323`.
- The companion KMB is `GVQCC_QV2_889Q_THREE_ROTATIONS_RESEARCH.kmb.zst`, SHA-256 `beba03365912c446f8490d62397dfde76fd7667247d6ea51a587dc77b7e3255c`.

The Lean 4.35.0 checks in `proof/check.sh` cover local identities including the selector, the syndrome coordinate change, invariance of the ideal dual-mask phase, the comparator and commuting XORs. They do not certify the full decoder on arbitrary inputs. The upstream compiler attribution is in NOTICE.

## Decoder behavior by error weight

A separate matched diagnostic generated 64 fresh inputs at each error weight from 0 to 35, with data seed 202612071659 and a new measurement seed per batch. Both circuits failed restoration on the same 960 of 2,304 inputs. Every sampled input of weight 1 through 15 failed, and every input at weight 0 or 16 through 35 restored correctly. Both circuits had 64 workspace failures, all at weight 2. Absolute phase errors were 504 for PR 670 and 507 for the candidate; every phase error occurred on a failed restoration. Both restored the public mask on all 2,304 inputs. This identifies an inherited failure across the sampled low weights. These observations are finite-sample results.

## Fixed-input replay of the official counterexample

On the parent notebook salt, official shot 7,443 (zero-based; batch starts at 7,424) has weight 33. Replaying the same full batch with the parent's published input seed and measurement seed reproduces the error on **both** circuits. Both return an incorrect syndrome and raw phase on that shot. Workspace and the public mask restore correctly. The official evaluator counts phase errors on restored shots, so it records this as one value error and zero phase errors. The candidate's own notebook salt sampled a different batch and observed zero errors. The large difference in the notebook component cost primarily comes from this change in the error confidence bound; it is not evidence of a repaired decoder. Across that fixed batch the executed paid total falls by 623.

## Official local DQI evaluation

Both circuits completed the unmodified DQI verifier with KickMix 1.0.0, batch size 256, 102,400 shots per salt and log2(delta) = -128. Official sampling uses each circuit's canonical hash. The two paired comparisons above isolate the circuit change with identical inputs and measurement seeds. For the native reaction-depth calculation large temporary buffers were file-backed. The returned native depth is 10,872 for both circuits.

| Salt | PR 670 paid/shot | Candidate paid/shot | PR 670 component cost | Candidate component cost | Parent value/phase errors | Child value/phase errors |
|---|---:|---:|---:|---:|---:|---:|
| empty | 332922.176191 | 332920.167021 | 313,438,958,466.59 | 313,437,066,876.98 | 0/0 | 0/0 |
| notebook-verification | 332922.150195 | 332919.882617 | 314,878,447,202.76 | 313,436,799,116.55 | 1/0 | 0/0 |

An independent build from the distributed source and PR 662 input reproduced all 945,663,169 raw candidate bytes. The decoded KMB SHA-256 matches the official evaluator's canonical hash. This is an 889Q research result and has not been integrated into a three-task submission.
