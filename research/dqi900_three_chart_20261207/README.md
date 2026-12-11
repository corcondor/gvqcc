# 900Q DQI: three charts using two projections — research only / NOT ADOPTED

Exact parent `GVQCC_score_verified.zip/dqi.kmb`, SHA256 `fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb`, 159078348 instructions, 318485 static paid. No substitute parent. Preserve Syed Asad Ali et al. Apache-2.0 LICENSE/NOTICE from the supplied archive. Do not merge or submit.

Native KickMix 1.0.0 CPython 3.13 installed offline from #182 artifact 15182285964; wheel SHA256 54f9272f792de4c37104212e331febc865dba66ac929eeb23bf2c48839354c5e. Python 3.13, official legal-input sampling distribution transcribed from Inzainos/quantum-circuit-compilation@4277c767440df9efb8a90860ae2ce47028e46ba9. All results are actual sequential native replay of five slices with identical HMR seed 1230401; all nine KMB columns and register maps independently byte-compared against full physical serialized files. This is not the official scoring CLI.

## Measured native results

| panel | parent paid sum | original shift paid sum | reciprocal paid sum | new three-chart paid sum |
|---|---:|---:|---:|---:|
| ordinary 64, seed 202612070832 | 20212871 | 20212717 | not run | not run |
| ordinary 256, seed 202612070832 | 80849347 | 80848379 (supplied receipt) | 80848709 | 80848192 |
| independent ordinary 256, seed 202612070933 | 80849567 | 80848621 | not run | 80848522 |
| stress 96, seed 202612070832 | 30319731 | 30319456 (supplied receipt) | not run | 30319390 |

All ordinary panels had zero value, scratch, mask and phase errors, same raw output hash as parent. The two ordinary 256 panels save 187 + 99 = 286 additional paid over original two-chart selector (0.55859375/shot); first panel original two-chart comparison is the supplied matching receipt, second is freshly measured on both. No independence claim for ordinary64 vs ordinary256 using same seed. Stress: parent and new three-chart union36/96, value34, raw phase20, scratch0, mask0; original shift raw phase22. Same error-index set, different stress raw output hash. Inherited low-weight failures remain; no absolute correctness, no official score/adoption.

Original shift SHA `09340647e0a520b996e8ba427c8643efd7996fb1822d8c1bc403d21fcadb3d26` regenerated exactly. Classical projection SHA `85d6c10098b8cd86573f39b4bdaa745fa28660d2a8df43769ccea5d9b706a5e3`, 4026 guards, 96 dummy HMRs. Reciprocal SHA `b70bb27c62bbe3676ba1bed7f5e8bbe74714a6a097fdea8ecb5bb3a7daaf676c`, 390871023 ops. New three-chart full SHA `26688d282c48775814da55d85f389f26e3fad8ebb84d453ddf99b540b12e57c1`, 391174643 ops, 3393966980 bytes, 900Q, 318485 static paid, 2082643 classical bits. Five slices lengths 114692723, 114938495, 1926883, 159078348, 538194. Byte mismatches 0. Three-chart threshold 4018 = median of supplied ordinary64 identity projection. It evaluates shift and reciprocal only; identity fallback is NOT an exact measured-cost comparison. Per-input non-increase is not guaranteed. Full three-projection construction would exceed the 499M research budget. Conservative constant propagation removed only 104232 instructions per projection (not integrated).

## Algebra and reproduction

Write S_i = sum_j e_j alpha^(ij) for i=1..70. Under j'=-j, e'_{-j}=alpha^(71j)e_j, S'_i=S_(71-i). Dual mask M'_{-j} = mult(alpha^(-71j))^T M_j preserves the binary phase pairing. All 4095 inverse multipliers and 49140 basis-coordinate rows checked by the emitter, and the two physical transforms are undone after the parent. No extra quantum line or paid gate. Select chart in-circuit, not from input labels: min(shift, reciprocal) <4018 activates lower count, ties prefer shift; otherwise identity. No guarantee when dummy HMRs or inherited bad histories affect the estimate.

Copy original supplied `GVQCC_900Q_two_coordinate_PAID_RESEARCH_NOT_ADOPTED(2).zip` sources to a working directory, keep its notices and stress NPZ private; copy the exact parent to `actual_parent.kmb`. Run original cell_scope and cell_project, then original emit_selector.py to recreate five slices. Run emit_reciprocal.py and emit_three_chart.py from this research directory copied into that same working directory. Use companion replay_native.py and check_concat.py from evidence archive, with actual_parent.kmb argument; the native sampler is explicitly seeded. No raw private circuit or input data committed. Lean 4.35.0 was not executed in this session, nor official 102400 x2 salts. No Kaggle submission, no main merge.