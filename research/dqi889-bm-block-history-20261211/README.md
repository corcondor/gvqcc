# BM block history reconstruction — 2026-12-11 JST
Status: independent arithmetic reference and physical local KMBs; NOT ADOPTED. No full DQI, no score update, no official or native KickMix results.
## Scope and duplicate-work check
Read main AGENTS.md (blob 69c579cadae50cf5a500fd2411d8bd0dec1e9af4). Current first-stage target: 889Q or less, both official salts <315000 mean paid and zero errors; longer-term 300k/285k. Keep full decoder correctness. Compared #496 (inversionless BM), #303 (half-GCD/Pade, 142-word bottleneck), #394 (rank-42 transposed middle products), #671 (shared convolution), #672 (projective scaling). The present work extends the known coefficient-based history recovery to a whole arbitrary negative-counter run; it does not repeat scalar BM optimization or claim global novelty.
## Papers and implementation correspondence
- Gu, Kemeny, Yelin, Lukin, arXiv:2610.22367, https://arxiv.org/abs/2610.22367 ; companion https://github.com/andigu/uncompute/tree/main/tasks/dqi-reed-solomon/circuits/discovered (README blob 76f74143068a063dc908b53d58a3e9b636bb89e2). Borrow tie-pivot gauge C0*delta=1 and coefficient-based recovery; their field convention, fixed mask, space budget and error allowance differ. Their single-entry history stack is not an all-input guarantee. Extend the already published scalar coefficient formula to blocks, rather than claiming that formula as new.
- Van Barel and Bultheel, Look-ahead methods for block Hankel systems, JCAM 86 (1997), DOI 10.1016/S0377-0427(97)00164-7. Inspiration for processing degenerate stretches as blocks; not a direct reversible port.
- Bostan, Lecerf, Schost, Tellegen's Principle into Practice, ISSAC 2003, DOI 10.1145/860854.860870. Transposed interpolation idea applied using #394's tensor and middle-product structure.
- Sarwate and Shanbhag, High-Speed Architectures for Reed-Solomon Decoders, 2001, DOI 10.1109/92.953498. Compare inversionless update with #496. Do not blindly repeat its multiply-heavy recurrence; reuse the live inverse diagonal C0 inside a gap. This implementation is not fully inversionless.
References reviewed at abstract/companion-documentation level; full paper derivations not independently replicated.
## Algebra
GF(4096), primitive polynomial 0x1053. With unshifted template Q, replacement at r forms C_start=z^m0*T+w*Q. Previous nonnegative balance p implies d=m0-1-p<m0. The negative-counter run has length g<=d. After it, C/Q=w+A+z^m0*T/Q, where A=sum(alpha_j*z^j,j=1..g). Since g<m0 and Q0 nonzero, coefficients 1..g give the entire history A. Undo the run by C <- C+Q*A. Control history is still needed.
Forward: D_j=[z^(r+j)]C_start*S, T_i=[z^(r+i)]Q*S, j=1..g; T0=1/C0. Solve alpha_j=C0*(D_j+sum_{k<j}alpha_k*T_(j-k)). Use transposed products for D,T and a balanced triangular solve, then update C by one polynomial product. Audit-only snapshots do not feed field-valued reverse history.
## Measured results
history.py: 694 raw-syndrome cases (64 random+630 forced), 48580 forward/reverse rounds, maximum gap 34, no errors.
block_bm.py: 1024 random+630 forced raw-syndrome cases, locator/phase/reversal errors 0. Random scalar/block variable field products both 1705068; forced 874873 -> 720847 (17.6055% reduction). Inversions unchanged in both groups. These are input-dependent CPU operation counts, not circuit paid.
Physical stages: two banks of 35 coefficients, local scratch, dynamic public mask of 420 coefficient bits. Compute quotient, apply coefficient phase, restore. 889Q for each stage. All 144 tensor basis checks passed. Naive 595 cross products vs balanced 147.
|KMB|paid/shot|ops|SHA256|
|---|---:|---:|---|
|naive|57336|1676412|02853fdce14c2556b46ae85d42cfc2ad2014a7d7d068b0eddb9f6244de4a6f24|
|block|19704|1512048|d14c2afee96c3aefac1f95a96cb9b4eac05b7ab378fac7b8ae0b5fdfcd16ba29|
|unit_block (Q0=1 only)|12348|1314036|88f56d68d0dea020fd4a9510c337409c718d15d81d33b0e6b557c38859d47ad8|
|tower_block|18714|1492570|71e737da9f8628557c20958848ef75f5bd7b2ddae0912617cd780df9e6af7f04|
|tower_gap (coherent 6-bit gap register)|19054|1493374|1f650c62371d9df27c9c55970ee6c3435e14583940e722fae1128924b248f8c6|
Independent C++ replay: 768 per KMB and another 4096 for tower_gap (all Q0 values); 7936 lane-circuit executions, 7679 valid quotients, 257 excluded-denominator restore-only tests. Zero errors in phase/value/scratch/intermediate checks. No HMR. Q0=0 is outside the quotient contract, and tested only with zero mask. 19054 paid is fixed even for short gaps. This is NOT a 19054-paid raw-syndrome decoder.
## Proof and integration
History.lean contains 10 local lemmas (balance, gap, coefficient recovery given factorization, triangular uniqueness, threshold, arithmetic budget). Local Lean unavailable; CI requested, not asserted passed. No native or official tests. Need in-place raw-S/control-history layout, restore seam, and full schedule cost before any adoption. The 840-bit raw S and both coefficient banks are not simultaneously allocated in this stage. Coefficient mask is not the official full E mask. No expectation savings from gap probabilities without coherent compilation.
## Reproduce
```sh
cat sources.tar.xz.part00 sources.tar.xz.part01 sources.tar.xz.part02 sources.tar.xz.part03 > sources.tar.xz
echo '8a804709e92caeed5225cd58632263f1c000b211dc4d4f78b142fd21988be66f  sources.tar.xz' | sha256sum -c -
mkdir -p src
tar -xJf sources.tar.xz -C src
bash src/reproduce.sh
lean -DwarningAsError=true src/History.lean
```
Source archive exact SHA verified before splitting; all four git blobs matched local blob hashes. KMBs and original local receipts supplied as session ZIP; deterministic generator and KMB_SHA256SUMS here. Source tree/CI are intended to reconstruct physical files, not a claim that binary files are already archived in GitHub.
No submission, merge or adoption.
