# Field8 projected polynomial residual oracle (research)

Follow-up to #360. For four degree-at-most-16 polynomials over GF(4096), R=AB+CD has degree at most 32. Replace three independent extension-field samples with eight independent uniform base-field samples, giving a 96-bit evaluation vector. Directly contract the symmetric rank42 output directions against a 54x96 fresh Toeplitz projection, not a materialized product bank. Use the transpose of those same classical weights to repay HMR of the projected residual. All 816 input bits are restored. The seed is produced by fresh HMR of a clean scratch, independently of the input. For any fixed nonzero residual the evaluation miss probability is at most (32/4096)^8=2^-56. An independent Toeplitz projection adds at most 2^-54 on a nonzero evaluation vector. The total conservative bound 2^-56+2^-54 equals #360's bound (about 6.94e-17). This is not a bound on existing DQI decoder errors or a fixed-seed worst-case operator norm.

Actual serialized native KickMix 1.0.0:
| variant | Q | static paid | instructions | mean executed paid, 512 tests |
|---|---:|---:|---:|---:|
| #360 recorded local kernel | 888 | 852 | 893750 | not independently rerun |
| Field8 | 888 | 758 | 662727 | 740.69140625 |
| Field8 | 900 | 746 | 662691 | 734.84375 |

Both new variants: 256 inputs x2 measurement histories, half exact zero residuals and half nonzero, including 32 degree-32 residuals with 32 distinct roots. State restoration, phase, classical and quantum scratch all clean. For each variant another 512 native tests expose the actual runtime seed in a diagnostic register and independently compute the field evaluation and Toeplitz parity; all match. Rank42 tensor basis checked on all 144 pairs. 2048 total forward tests, not independent circuit-score verification. No fixed or selected verifier seeds.

900Q KMB SHA256 61eb597d1cc84af6c4cdae542bf7a5b45efd9ee3e8f5efb960e4ae10e312ae57; 888Q KMB 69cb922f6bc04d2121715c17b40a29bd13e83b2c64456d036ce2d4fc1ed1a206.
Source, four KMBs (two diagnostic), logs, and receipts in companion GVQCC_Toeplitz_Field8_Residual_KickMix_Research.zip SHA256 13e69f45fa41de69aecf829a0a8bf56c040edb870fa5c786ad8ac94a4517ff21. No large binaries committed.

This PR registers nine local Lean declarations and strict CI. No full physical residual-only seam in adopted Gray128 is certified, no official score gain, no new complete DQI/Chem/InvSqrt circuit, and no submission. #361 is the other session's actual fusion (318030 static, +36 vs adopted, inherited dense restoration faults); overlapping gauge patches cannot be summed. Preserve main and adopted submission artifacts.
