# C44 boundary affine shear — 2026-12-05 JST (research FAIL)
Parent NPZ SHA-256: `9c40b7f01224fcc33550e311432eef8dbd474a8e4b929b7fdc269450ebedad3c`. Source: PR #635 / Library GVQCC_C44_B127_R9_3225_ContinuousFeedback.zip. FeMoCo reference and fixed shifts were checked by the supplied verifier loaders. Constraints: R9/B127/C44, brot=7, J=5, ANGLE <=128Q, 3225 paid/pass, errors <=20 mHa, no submission.

## Executed results
| Variant | e1 mHa (official numerical kernel) | e2 mHa (official numerical kernel) | static paid | ANGLE Q |
|---|---:|---:|---:|---:|
| Parent | 19.9999999000 | 20.547834276694116 | 3225 | 128 |
| Fixed-word coefficient control, 80 iterations | 19.9999999500 | 20.547834269660503 | 3225 | 128 |
| Boundary shear, bank 2 word 0 bit 0 XOR selection bit 10 | 24.5825263692 | 20.708215396825030 | 3225 | 128 |

The fixed-word reduction (7.03e-9 mHa) is negligible and does not establish a practically improved frontier. NPZ SHA-256: 13f136ba2ed1e76e6352716aa18b673e2d951e2b245f99a9e8bcb214b4760125. Shear NPZ SHA-256: 804522a54810927646809c6015bfb2763641af08cdfcbf013c663903af9cac45. Both fail physical acceptance. No score update.

## New search class
For a bank's output z, choose a binary functional c(a,z_without_target) of selection bits, the other 34 live output bits, and a constant. Map z_target to z_target XOR c. The shear is involutive because the control excludes the changed coordinate. Appending it to bank k and prepending its inverse to bank k+1 preserves the original internal input and each measurement correction while changing the loaded word table; no paid gate or ancillary wire is introduced. This differs from an internal CCX/cache rewrite. The emitted best screen candidate uses two CX gates (bank 2 end and bank 3 start). All 15 serialized KMBs checked independently in both directions: 36,570 legal transitions and 3,761,834 phase/address checks, no mismatches for parent, fixed-word control, or shear. Instruction count 587674 -> 587676 for shear.

Separate address conjugation experiment: 52 distinct nontrivial group partitions induced by a legal-domain-preserving parity-controlled flip of address bits 0..3. Conditional rank44 spectral fits with other group factors held fixed gave a best combined e2 of 68.29189294 mHa (not a global lower bound).

Output shear screen: 150 targets (75 angles times low two bits), weighted GF(2) row-pivot duals, pairs, and single controls, protecting physically sensitive rows. Retained 600 target/mask recipes. Nine distinct selected phenotypes finished three joint block-spectral refit sweeps. Best was bank 2 shear above. These are finite tests, not impossibility proofs. Next useful direction: coupled multi-bank synthesis of physically desired residual directions with an exact global paid-budget constraint, rather than further fixed-dictionary scalar iterations.

## Verification boundary
Executed independent exact bitset interpreter and official FeMoCo numerical kernel on verified words. Native KickMix wheel is CPython 3.12; this environment has CPython 3.13, import failed on _PyThreadState_UncheckedGet. Lean was not installed. New candidate has NOT been run through Native KickMix or Lean. Do not treat static paid count as newly measured expected paid, or numerical physical FAIL as a score. No Kaggle submission.

Attribution retained from PR #635 / source archive (Syed Asad Ali and other upstream contributors). The research artifact is a separate local ZIP, not committed here.