# 3187 / 900Q rank-adaptive projected-coordinate loan — native ABI repair

Research only. Original builder Syed Asad Ali (Apache-2.0); retain inherited NOTICE and LICENSE. Prior work #585, #618, #619, #621, #273. No merge/adoption/Kaggle submission.

## Critical correction
The supplied 781a0ced… research tape **fails Native KickMix 1.0.0 loading**: "Malformed circuit data: bit data isn't supposed to be tagged." The independent simulator had interpreted the top bit of a classical operand as negation; the native KMB ABI disallows this. Do not submit or adopt that tape. Replace each of 42 negative PUSH conditions by BIT_STORE1 on a fresh private complement bit, BIT_INVERT under the positive flag, then PUSH on the complement. Two new classical bits, 84 instructions, no quantum changes. Independent column-only lower_conditions.py recreates the regenerated fixed tape byte-for-byte. New SHA256 5c72489e412dbd961ef7d52ccddd6d24fcdbf71fc0c4505ea4614ef7f4960f33. 900Q, 694082 classical bits, 159907831 ops, 317985 static paid (mutually exclusive branches).

## Fresh executions, repaired tape
* Local exact-source replay, 3 x 1024 arbitrary-boundary cases: no q/phase/external-HMR differences.
* Independent full paired legal-input replay, seed 202612061, 256 shots: 80844327 -> 80844098 paid, -229 or -0.89453125/shot; 20433981 -> 20434096 HMR (+115). All raw/absolute value, phase and public-mask errors zero. This replaces the earlier -331 sample; do not combine the two.
* Native KickMix 1.0.0 recovered from #273 artifact 15252932248, exact complete repaired circuit, official legal-input sampler, seed 2026120693, 1024 shots: value 0, raw phase 0, mask 0; 323415919 paid (315835.8583984375 mean), CCX 316546028, CCZ 6759299, CSWAP 110592, HMR 81743664. No claim of matched native paid reduction or official score.
* Chemistry 3187 and InvSqrt 36Q unchanged. DQI parent projection approximation inherited; no new collision bound claim beyond the parent.
* Official 102400 shots at both salts **not run**. New score not established.

## Reproduce
Use the owner companion archive with the exact prior rejected raw DQI and original 96-product parent (SHA pins in receipt.json). Run `python lower_conditions.py REJECTED.kmb FIXED.kmb`; rejects wrong parent or wrong result SHA. Full generator, maps, paired test, native verifier source and receipts are in the companion research archive; large binary and table data are not committed here.
`python fixture.py --native` generates SHA-pinned normalized 6/7/8-scratch local phase kernels, tests them on native KickMix, and generates Concrete.lean. The Lean checker certifies the local symbolic phase/clean-scratch behavior and cost of those three concrete macros and complement/repayment laws. This is **not** a full DQI proof or proof of seed-dependent boundary reachability. CI status must be inspected for this exact commit before claiming Lean PASS.

## Attribution
Copyright 2026 Syed Asad Ali, original builder, Apache-2.0; work based on the VQCC own-circuit portfolio and inherited notices. See repository license and companion archive's src/NOTICE and src/LICENSE.txt. 
