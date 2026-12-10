# 889Q raw-syndrome transposed phase candidate 74bac5f1

Research only; NOT a submission, NOT certified. Replaces the short branch of 17085402 with the exact general rational-function reconstruction from 000523bf and a new transposed norm/Forney contraction. This does not implement the previously discussed complete transposed Bezout solve.

- Whole raw SHA256: 74bac5f1a66e066bc0e2594ac300519010dbc208be30d207683c5280496203e3
- Whole zstd SHA256: 1938df35a421254697ad81aad75555f326dfc71102f4a44f28f78a0f64da019e
- 889Q, 272556 classical bits, 300561365 instructions.
- Inner static paid: 6982539 vs 7338804 on exact-general 000523bf (-356265). Short parent 17085402 inner paid 8226; this candidate is far above the short-branch target.
- Splice outside 1532104034 bytes verified identical SHA256 8f908de59e014247081643d36c9afd9574ca61909ab945ec083143fb95ccc5df.
- Stock official CLI attempted on Vercel 4GiB RAM; killed by cgroup OOM (oom_kill=1); no completed official shots. Do not infer correctness or score from build. CI repeats build and official verification with larger RAM.
- New gate logic preserves root flag until phase application, uses a shared six-bit inverse-norm factor, transposes the public-mask multiplication covector, and uses measurement-assisted root cleanup.

Build inputs: release dqi889-rank-completion-20261209, exact parent 17085402 and 000523bf reproduction archive. See workflow for pins. Original source LICENSE and NOTICE retained in extracted archive.
