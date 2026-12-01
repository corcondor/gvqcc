# Weighted CRT phase echo + reciprocal-locator contraction (research only)

Full baseline is #428 v6.2, not a packed-root component. Reconstructed raw SHA256 8fee4d46e66eff350209c9f47d9189ef16cc6fe757ea0b54132be27387755fa7; 900Q, 498903339 instructions, 317958 static paid. Re-ran ordinary/fresh 512 each (316088.28125 / 316104.349609375 paid, all five error counters zero). Independently generated two sets of 1536 legal weight-35 cases and replayed entire v6.2 (3072 total, all five error counters zero). Inherited dense restoration and zero-phase errors are not repaired. Not an official score run.

## Actual component fusion

Read #432/#433/#435. Reuse #435 weighted CRT forward and inverse charts and dual mask exactly; remap #432 borrowed DFS phase kernel to disjoint physical data/work sets per slot. Preserve weighted CRT ABI. The roots are still generated temporarily in this KMB. Actual packed-CRT component at 895Q:
- SHA256 b157f4b9b0fde03571300f2add2abfefece0f56193822ecc1d1073f724182856.
- 37913 → 35109 static and mean executed paid; 35109 CCX, 0 CCZ, 16612 HMR, 5089710 instructions.
- Forward chart 3247, root phase 28615, reverse chart 3247. 34 root slots cost 798 each using 60 scratch lines, singleton 786 using 72 scratch (loan included). Chart calls keep all borrowed data disjoint from active root/weight/work.
- Independent C++ replay of actual serialized bytes: 6144 inputs x 3 HMR histories, 18432 checks, five error counters zero. Native KickMix 1.0.0: two independent 512-input panels x three histories, 3072 checks, all five counters zero. Native reaction depth 64. Different HMR structures need not have same coin histories. Component-only, not a valid full decoder.

## New rootless architecture

Let x_i be distinct nonzero field points, e_i errors, S_k=sum e_i*x_i^k, P=prod(X-x_i), d=deg P. Convert each public 12-bit mask to its trace-dual value h(x) via field trace, interpolate g(x)=h(x)/x on nonzero field points by 4095-point inverse-sign finite-field DFT. If r=g mod P, desired phase=Tr(sum r_j*S_(j+1)). Degree zero gives zero. No individual root, error value, or numerator polynomial needs to be recovered in this arithmetic reference.

#436 identifies a more useful physical gauge Lambda(X)=P(X)/P(0), constant one. Set Q(Y)=Y^d Lambda(1/Y), monic with inverse roots y_i=1/x_i. Choose weights w'_i=e_i*x_i^d; moments sum w'_i*y_i^j = S_(d-j). Interpolate g_rev(y)=y^d*h(1/y) and reduce modulo Q. Then phase=Tr(sum r'_j*S_(d-j)). This avoids normalization of Lambda by its leading coefficient. Both variants implemented as *classical* exact reference using BM/DFT/Horner; monic locator 1536/1536, direct contraction 240/240, reciprocal contraction 240/240, weights 0..35 covered. Need a cheap reversible quotient reduction, joint moment readout, transformed public gauge and lifetime certificate. Not a raw-S KMB.

## Physical seam audit and new readout

Coarse scan: 622 actual v6.2 snapshots on 1536 legal weight35 inputs, no monic locator affine coordinate in tested span, no full monic locator||moments or numerator chart. Fixed physical-word projective scale screen across 102 groups also no nonconstant common two-word scale candidate on sampled cuts. Restricted negative results only, superseded for normalized locator by targeted #436.

Imported the two exact #436 matrices/KMBs (no refitting). Mapped v5 cuts by exact +137410 instruction shift. New unrelated seed set 9236011..13, 1536 full v6.2 replays correct. At cuts 468125722 and 472769740 the original readouts exactly yield all 420 coefficients of Lambda and restore all 900 wires under inverse. No amplitude or moment seam established. #436 earlier affine-clean bound was 10 lines at these cuts; not enough for the 895Q packed CRT donor. Do not assume its empirical linear readout relation is universally proved.

Blocked XOR elimination + transpose synthesis, exact same matrices (28 parameter trials each):
- 83793 -> 38119 ops (SHA d1c96a199801ac621fecc07d0a11e3a47fd72334e831c9449f78d985d4bfd9a4)
- 84599 -> 38152 ops (SHA b67016df72a6cda430923386002b40216921522a05b322c834f66ad008805609)
Both zero paid, 900Q, exact all matrix rows verified and serialized columns re-read. This is connector synthesis, not a new full decoder.

## Measured budget; do not claim a full gain

All 4025 phase windows on v6.2 were located by validated index shift, each 11 static paid. Actual ordinary and fresh panels each spend 22619124 paid over 512 executions (=44177.9765625). If *only if* they are replaced by a semantically equivalent 35109-paid phase stage and all other costs stay fixed, connector/gauge/return overhead must be strictly <8964.626953125 paid to meet 316000 on fresh panel. Full current instruction count leaves only 96661 instructions to 499M. New affine readout roundtrip is 76238 ops and fits that headroom alone. Inserting the donor after the #436 diagnostic excision and readout roundtrip would give 503888162 ops. Even hypothetically replacing the whole 4643652-op phase region by this donor+readout would give 499425635, 425635 above the cap; neither is a semantic splice. Also the donor wants packed CRT, not Lambda. #436 diagnostic excision showed nonzero residual phase on many lanes, so gauge correction is mandatory. Do not subtract donor improvement from v6.2. No full-circuit paid gain, stress repair, official 102400 verification or new score.

## Lean verification

Lean 4.35.0 strict CI commit d880cdf5ef10cd77a59100fa9269d21d65d5901d, job https://github.com/corcondor/gvqcc/actions/runs/46544359116/job/142291041791 : 17/17 PASS, warnings as errors, allowed standard axioms only. Generic finite weighted sum exchange, exact quotient contraction given polynomial division/root premises, reciprocal moment identity, dirty echo, numeric budget. No proof of BM/DFT/entire compiler or whole KMB. Main and submission unchanged.

## Recipe

Owner source archive includes exact generators, KMBs, #432/#435 donors with upstream licenses, #436 matrices, source/receipts. Reproduce v6.2 from the #428 archive and same v5/mux parents; check SHA above, then run:
```
cd repro
python build_fused.py 895
g++ -O3 -std=c++20 -march=native independent.cpp -o independent
./independent weighted_borrowed_895.kmb 12 3
python native_weighted.py weighted_borrowed_895.kmb 512
cd ../seam_new
python gen_fresh.py
python rootless_reference.py
g++ -O3 -std=c++17 -march=native capture.cpp -o capture
for j in 0 1 2; do ./capture ../v6_2.kmb panel$j.bin result$j.bin; done
g++ -O3 -std=c++17 -march=native rank_locator.cpp -o rank_locator
./rank_locator
python projective_probe.py
g++ -O3 -std=c++17 -march=native seam_cost.cpp -o seam_cost
./seam_cost ../v6_2.kmb /path/to/panel0.bin cost_panel0.bin v6_windows.tsv
cd ../reciprocal
python gen_fresh.py
g++ -O3 -std=c++17 -march=native snap_chart_v6.cpp -o snap_chart
for j in 0 1 2; do ./snap_chart ../v6_2.kmb panel$j.bin result$j.bin chart$j.snap; done
python check_fixed.py
python block_readout.py
```
Raw full tape and raw panels are not in repository. Latest full source #428, readout #436, phase components #432/#433/#435, HMR #425, quotient/phase theory #409/#410/#412. Source hashes and receipt outputs in companion owner archive.

References: Khattar et al., Verifiable Quantum Advantage via Optimized DQI Circuits, https://doi.org/10.1103/2cxf-9srg (in-place EEA); Bostan and Mori, https://doi.org/10.1137/1.9781611976496.14 (fast recurrence/modular powers, not a cheap arbitrary 4095-term weighted contraction by itself); Patel, Markov and Hayes, https://arxiv.org/abs/quant-ph/0302002 (blocked binary linear synthesis); Low, Kliuchnikov, Schaeffer https://arxiv.org/abs/1812.00954 (dirty borrowing); Gidney https://doi.org/10.22331/q-2018-06-18-74 (HMR). No adoption or submission.
