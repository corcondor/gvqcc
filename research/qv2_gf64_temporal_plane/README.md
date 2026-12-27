# GF64 time-dependent inverse chart (889Q research, NOT ADOPTED)

12/08 JST cross-session follow-up. Original QV2 m4: Matt Liston; original DQI builder Syed Asad Ali; #501 source and exact upstream NOTICE/CREDITS retained. Apache-2.0. Do not merge or submit.

## Baselines and negative evidence
- #674: 889Q official empty 332920.167021; broad 108/1024 and all sampled weights 1–15 fail, parent notebook shot 7443 (weight 33) fails on both. Candidate own official salts do not reproduce that error. Not the other-session reported 314726.11 paid / 4096 inputs (phase-restored variant separate; exact new KMB/hash unavailable). Do not add deltas from these lineages. 
- #501: actual local 19-Q-index KMX (18 active wires, unused q12), 19 CCX, 6 HMR, 380 ops. Recovered exact SHA 050ad803cb4f739b0a8c0a3bb1b5f90a37731993a999b4829e93b51b35e45761. #496 21 CCX and #518/#521 four-product scalar trace phase are different interfaces. #661 quotient-only recovery impossible, #672 fixed-profile post-locator result, #671 reciprocal changes off-chart phase; do not repeat.
- Public source pin: https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/3d8ef1950ec861816d6a9d0daeb47898f070679d/src/dqi/qv2_m4/kit/repo/tools/dqi_pair_v12/npclose.py (blob f1e53afd9bf82a953c5613c401bdde8ababbe416). Original step 4 allocates child norm and invokes deferred six-bit inverse and repay_norm_entry; step 5 scales four quarters; step 6 recomputes norm for phase. Full pinned kit requires official native runtime and verifier hashes. Neither upstream full KMB nor current 314726.11 KMB recovered.
- Vercel project gvqcc-score8-compute inspected read-only (recent sandboxes stopped, no persistent drive); no new billed sandbox. Parallel literature search and Firecrawl research index identified Itoh–Tsujii and low-space multiplication; TinyFish Kaggle discussion fetch returned CSS chunk error; public GitHub mirror available. External references: https://arxiv.org/abs/2511.20618 and https://arxiv.org/abs/2501.16136. These inform arithmetic, not claims of a new competitive result.

## Algorithm
Extract exact 10 product control pairs and 6 output masks from #501. After the initial six norm CCX, let n=(a,b,c) and f=(a xor b xor c xor bc, ab xor c, b xor c xor ac). A nonzero XOR of the three f components can be implemented by one product of two independent linear forms of n plus an affine correction. Hold f2 xor f3 (direction 6); rotate a single line f1 -> f2 -> f1 xor f2 (directions 1,2,3). Three planes (1,6,7), (2,4,6), (3,5,6) cover all ten exact products. The transition is an XOR of a direction, not a new clean host. Linear outputs are split over the first two charts; last two directions measured with exact degree-two phase repayment; original norm cleanup unchanged. Each output product's controls are synthesized by an invertible row chart, preserving arbitrary dirty target by CX conjugation. No target bit used as scratch.

## Actual local results
| metric | parent #501 | temporal-plane |
|---|---:|---:|
| Physical max index+1 |19|17|
| Actually used wires |18|17|
| Extra scratch (excluding 6 source + 6 dirty output) |6|5|
| CCX / paid |19|20|
| HMR |6|5|
| Gates (excl register declarations)|380|393|
| Exhaustive independent bit-packed checks |262144|131072|
| Errors |0|0|

Candidate SHA256 535b71b6955f27ee7306dc93f94e0e9739924562f97c763b8c6fc68217c5d548. 64 source x 64 dirty target x 32 HMR histories; all source, scratch and phase exact. Parent test 64 x 64 x 64, excludes the unused q12 dirty flag tested in #501. Local result is width-for-one-paid trade, NOT improvement in paid over #501. Relative to original #496 inverse 21 CCX only a local saving; not a full circuit.

## Restricted no-gain certificate
Seven 2D planes; exactly three required for the extracted ten products (6 orderings). The 13 affine/feature columns and 10 quotient-product columns are independent (rank 23). Enumerate all unordered pairs of nonzero affine forms within each plane (4095 forms, 8,382,465 pairs/plane, 58,677,255 total). Reduce in the exact 23-column space; no non-unit quotient direction found. Thus no reduction by replacing pairs with a single product inside this *fixed span* and *two-feature chart* family. No global lower bound: new directions outside this span and cross-stage sharing are untested. This is a different time-axis restriction, not rerunning the previous 6299 synthesis trials.

## Reproduction
Run in this directory: python emit_stream.py; python candidate_blob.py (byte-exact check); python verify.py; g++ -O3 -std=c++17 joint_plane.cpp -o /tmp/qv2-plane; /tmp/qv2-plane < data.txt > /tmp/joint; diff -u joint_expected.txt /tmp/joint. Local results in receipt.json. Lean/native/overlay checks added separately; require actual CI receipt. Full 888Q and 314726.11 paid baseline are not measured. A source adapter may exchange 12 clean wires for 11 during inverse replacement; width reduction in whole tape requires lifetime trace and no alternative peak; do not extrapolate paid from unknown call count.
