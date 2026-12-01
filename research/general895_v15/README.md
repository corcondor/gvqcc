# V15 general DQI full-circuit experiment (not competitive, not a submission)
Parent PR #519 V13 general decoder; #522 zero-clean-scratch middle-product idea transferred into a variable-valuation chart, and #521's nonlinear-coordinate strategy adapted to GF16 using https://slopdealer.com/research/papers/mf-168/. This is not a direct transplant of the fixed-profile #520 or QV2 #521 GF64 gadget. #524 actual upstream QV2 baseline has a four-AND scalar phase; no standalone #521 saving against it is claimed.

Physical full KMB:
- parent SHA256 ea7b818025509962907bd23c8ef4d3b7f4969eb815f88299d0c2abf4bcf4bc36
- V15 SHA256 23e910c64f3826355081627067fd1a83fd9806da152e816d8056e3cfc9d00d36
- 895Q, 166919275 ops, 3009199 measured executed paid, 2603383 CCX, 405816 CSWAP, 2445023 HMR.
- V13 3057811 -> V14 3015645 -> V15 3009199 paid.
- Complete raw syndrome -> all-weight rational chart -> phase scan -> inverse chart.
- Matched 1836 inputs x 2 histories: 1260 forced leading cancellations, 576 random, all weights 0..35; independent AVX512 3672 shots and actual native KickMix 1.0.0 3672 shots, same fixture set, all error counters 0.
- 80 four-word blocks in the forward/backward chart. Forward paid 1297802, phase 413595, inverse 1297802.
- ~9.52x the current adopted DQI paid (~316111); do not adopt. No official score increase claimed, no submission, no merge.
- Local algebra certificates only, not a full circuit formal proof.
- This PR contains exact new source kernels and Lean; full driver, upstream dependencies, LICENSE/NOTICE, KMB, and raw receipts are in separately supplied research ZIP. Source ZIP SHA256 c212da220e6e8bb735b77a9c039a951fa58e12d314e2ae68933fbb3528ce854b.
