# Completed two-salt official-batch execution, 2026-12-10

Candidate raw SHA-256: 74bac5f1a66e066bc0e2594ac300519010dbc208be30d207683c5280496203e3.
Both salts' 400 official batches executed using Native KickMix 1.0.0 and the original verifier's sampling/simulation closure. Exact canonical tape hash checked. Both Vercel processes were OOM-killed during final reporting after all 400 batch results were logged (cgroup oom_kill increased to 2); no stock PASS JSON was returned there. The independent totals below are computed from actual batch logs with the original verifier's scoring functions.

| Salt | Shots | Value errors | Phase errors | Total paid | Mean paid |
|---|---:|---:|---:|---:|---:|
| default (empty) | 102400 | 0 | 0 | 139878267201 | 1365998.7031347656 |
| notebook-verification | 102400 | 0 | 0 | 139911509307 | 1366323.3330761718 |

Both satisfy the official statistical error criterion, effective error rate 0.0008660587301657926; cost target 285000 FAILED. Scores from official formula 1286057948062.6482 and 1286363580063.152. NOT ADOPTED.
- Paired 1024 shots: parent value0 phase85 mask0 paid290006724; candidate value0 phase0 mask0 paid1405896804. 160 short-branch executions inferred exactly from total delta / (6982539-8226).
- Kernel forced weights 0..35: 144 inputs x3 measurement seeds, 432 shots, all syndrome/ancilla/mask/phase errors zero.
- Lean 4.35.0 corrected DirectTranspose.lean and FieldCertificate.lean PASS; all 4096 packed coordinates norm/conjugation/inverse, bijectivity, 144 rank-42 basis products. Not a proof of the whole decoder.
- Tape audit: rational forward 3006012; inverse 3006012; coset phase 970515; total 6982539.
- Receipt archive (all 800 batch CSV rows, original logs, paired replay, scripts): verification_receipts.tar.gz SHA-256 e6b09dd1b46c0e5ce32160a202798adb0d1c03469a3aefe046982d43b3399858.
- Independent rebuild: https://github.com/corcondor/gvqcc/actions/runs/48510244060 ; full tape: https://github.com/corcondor/gvqcc/actions/runs/48510244060/artifacts/16384834610 . Stock CLI jobs were launched there separately; not yet confirmed at receipt time.
