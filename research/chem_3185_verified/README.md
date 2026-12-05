# Chemistry 3,185.0 Verified Package (`dfthcsos`, `128Q`) + `invsqrt.kmb` (`36Q`)

This branch contains the verified `3,185.0` paid/pass `dfthcsos` package (`sub_fused_0_1_5_7`), along with `invsqrt.kmb` (`36Q`) and official `verifiers/dfthcsos/verify.py` receipts for both salts.

## Official Verification (`verifiers/dfthcsos/verify.py`)
- **Default salt (empty)**: `PASS`, `78,016` shots, `score = 242778329.13144565`, `angles_toffoli_per_pass = 3185.0`, `angles_qubits = 128`, `num_ops = 653,294`, `submission_sha256 = ab77197fd5013b66cd2f599f9a71179fc00e8f5f940faff324dba95735dd508a` ([verify_dfthcsos_default.json](verify_dfthcsos_default.json))
- **`--salt notebook-verification`**: `PASS`, `78,016` shots, `score = 242778329.13144565`, `angles_toffoli_per_pass = 3185.0` ([verify_dfthcsos_notebook.json](verify_dfthcsos_notebook.json))

## Bank Breakdown (`128Q`)
| Bank `k` | Ops | 3Q Paid (`CCX/CCZ/CSWAP`) | Bytes |
|---:|---:|---:|---:|
| 0 | 70,529 | 240 | 634,404 |
| 1 | 52,878 | 231 | 505,381 |
| 2 | 37,525 | 205 | 337,876 |
| 3 | 36,634 | 200 | 330,913 |
| 4 | 37,090 | 205 | 334,041 |
| 5 | 53,509 | 231 | 481,916 |
| 6 | 37,907 | 205 | 341,278 |
| 7 | 52,561 | 231 | 473,352 |
| 8 | 37,653 | 205 | 338,912 |
| 9 | 36,627 | 199 | 330,782 |
| 10 | 36,354 | 199 | 327,237 |
| 11 | 53,780 | 231 | 484,467 |
| 12 | 37,939 | 205 | 341,666 |
| 13 | 36,166 | 199 | 326,757 |
| 14 | 36,142 | 199 | 326,605 |
| **Total** | **653,294** | **3,185** | **5,915,587** |

> Note: `dqi.kmb` (~1.40 GB) exceeds GitHub git single-file limits (100 MB) and is omitted from git history; combine `dfthcsos/` + `invsqrt.kmb` with verified `dqi.kmb` (`1a854030307cec0b...`) for full Kaggle submission.
