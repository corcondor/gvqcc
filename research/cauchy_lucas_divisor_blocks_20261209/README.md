# Short DQI: Cauchy / Lucas / divisor-period blocks (RESEARCH_NOT_ADOPTED)

AGENTS.md checked at blob b926d7a0231e29ce153f11360b3f3734a65ec009. Target: shortened <=285k paid, not the old complete decoder. PR #678 referenced. Local f8108a0e predecessor SHA256 f8108a0ef6f740587aa88ce6686424d97cf28399a8fa4a74080d778c697579f6 was verified; latest eligible full circuit bytes not recovered in this runtime.

## Implemented and independently tested
* GF(4096), 4095=3^2*5*7*13, 35th root subgroup. Rank-two Hankel displacement, two 35-point cosets, Cauchy rank-revealing elimination: 864 CPU cases (6 charts times 144 balanced cases), no rank/phase/syndrome errors.
* Fraction-free recursive 2x2 rational interpolation basis, divisor-period convolution and Strassen, divisor-lattice Mobius residue check. 27 configurations x 144 balanced inputs: 3888 CPU tests, no errors. Distinct holdout 576 all-weight cases (16 per weight): no errors; 2019.456597 counted field multiplications on average in the decoder basis solve. Baseline direct sequential CPU count 5285.027778. These counts exclude phase, fixed linear coefficients, reversible overhead and are NOT paid.
* Physical block KMBs: 13 generated, 512 independent serialized-gate replay cases each, 6656 total, no output or workspace errors. Dirty target XOR contract, 889Q header. Length 2 matrix: 1344->882 paid. Length 3 matrix: 3024->1470. Length 4 matrix: 5376->2058. Length 5 matrix-vector: 4200->1512. Length 7 matrix-vector: 8232->2184. Lucas shifts are linear; cyclic DFT length is a divisor of 4095. 
* Raw 70-moment Cauchy frame: 175196 instructions, 0 paid per direction, 1024 random arbitrary inputs, forward and roundtrip errors 0.

## Artifacts
Session research archive GVQCC_Cauchy_Lucas_divisor_blocks_RESEARCH_NOT_ADOPTED.zip (20485583 bytes, SHA256 ecd367b900ef1733f9765f8ad5f09c2d6349cf429ed64f2f99ffa4ae4ce3675c), contains source, KMBs, independent fixture, receipts, reproducer and SHA256SUMS; archive delivered separately, not attached to this commit.
Key raw KMB hashes:
- cauchy_frame_forward.kmb: 757e272bb36bac95ef8e2932269025ef6c38993ca4e567b90087d45230a01889
- block_7_7_2_1.kmb: 3da306e7be51a73c2efd42f4d1283c404a3b5a4088e19b78cac703d18b5391cc
- block_4_4_4_2.kmb: 1a3e317a17d39011f2b9e63026844d62abd4894f7e53f4631d8c10d7233cefe3

## Blockers and rejected methods
Finite-only Thiele simplification fails at poles; rejected. The successful CPU basis algorithm has not yet been implemented as a full reversible decoder. Need coefficient liveness inside 70 syndrome words, pivot history, exact phase, and inverse computation inside the short-arm budget (~10044 paid on PR #678 matched panel). A CPU root-dependent mask polynomial must not become an externally supplied input. A mere multiplication of counted CPU field products by rank42 does not meet the short-arm budget. Native KickMix CPython 3.12 wheel cannot import in local Python 3.13.5 (undefined symbol _PyThreadState_UncheckedGet). No full new candidate, Native official validation, Lean run, adoption, competition submission, or merge. The local component data is not an official score or a claim of full decoder improvement.
