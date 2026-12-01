# Guard-dependent cubic phase resynthesis (research only)

Objective: paid/CCX/CCZ/official score, not instruction count. #443 is the latest full-tape paid comparator available in the checked PRs (ordinary 316088.259765625, fresh 316104.328125). Its final raw tape was not recovered in this run. All new physical diagnostics use exact #428 v6.2 raw SHA256 8fee4d46e66eff350209c9f47d9189ef16cc6fe757ea0b54132be27387755fa7, 900Q, static paid 317958. Full independent ordinary 512-lane replay: 161837200 paid, 158315653 CCX, 3466251 CCZ, all five error counters zero; mean paid 316088.28125. This is baseline replay, not a new candidate.

## Architecture and measured results

For each fixed classical history, pull cubic phase products through the reversible affine frame. Form their homogeneous squarefree degree-three tensor T. Span of two-index contractions has dimension r; every CCZ contributes at most three independent directions, hence an affine-only realization on independent boundary variables needs at least ceil(r/3) CCZ. Lower-degree discrepancies are restored by free Z/CZ terms. This bound does not exclude new nonlinear coordinates, nonlocal debt pooling, or reachable-state identities.

Six actual three-CCZ seven-coordinate windows: all 12288 independent guard assignments, 1080 hypothetical saving cases, selected 3→1 cases verified over all 128 boundary words in Lean. But only eight guard masks observed in the 512-lane ordinary panel, each window: [0,9,48,68,130,256,304,1288], span ranks [0,6,6,6,6,3,7,5], executed CCZ [0,2,2,2,2,1,3,2]. No saving on those observations. Do not weight arbitrary guard assignments as legal inputs.

Additional physical screens:
- 6818 CCZ, 9936 affine pair comparisons, zero hits.
- Existing-CCX phase echo, 25165 backward tests, 20914 invariant nonlinear crossings, zero hits.
- Generalized shear transport: 310773 unguarded CCX/CSWAP, 5749786 pair tests, 5698985 commuting, zero hits.
- 104 affine/phase windows in suffix, 2703 CCZ, 90 balanced-scope windows analyzed (2445 encoded CCZ). First 16 active lanes per window: 38999 active terms, zero degenerate terms/shared two-planes.
- First active lane per window: 1698365 triple tests, joint linear span ranks {6:183, 7:1198, 8:1958, 9:1695026}, 183 exact resynthesis tests in span dimension ≤6, zero reductions. A larger joint linear span is only a conservative screen, not a rank lower bound for the sum.
- Direct HMR absorption: no eligible unused-target CCX followed by same-scope HMR with unchanged controls.

No new KMB or measured full paid improvement; no native official score; inherited dense/zero defects unchanged. No main merge or submission.

## Formal verification
Lean 4.35.0 CI run 46554640523, job 142326510628, proof commit 7c59038043c34af8540dbef53992d249bbed229a. 17/17 declarations audited, no sorryAx: four local Boolean identities including cubic contraction, six concrete span-size vectors (42 sizes), six truth-table equivalences and cost arithmetic. Extraction and general span-dimension bound are not themselves formally proved.

## Reproduction
Owner research archive GVQCC_DQI_GuardedCubic_PR445_RESEARCH.zip, SHA256 f72d54b9b04f6af27f85531ff8d2f8b1b4f24279daf2d730c103100c264f6486. Includes C++/Python scanners, local chart recipes, aggregated receipts and reproduce.sh. Run bash reproduce.sh /path/to/exact_428.kmb /path/to/ordinary_panel.bin (C++17, Python3, AVX512F/AVX512VPOPCNTDQ). Raw owner KMB and raw panels not committed. Key source hashes: small_synth.py 43facf761354880126c0fc5f5c416dad6f7cd2f26d51653b0bfa9bf442002a15, triple_scan.py 2d7ef92556225599a7d7e26250fbdfbf0a9225f3bbaabfa2ecfa191a56eb1e7b.

## Literature and design direction
Khattar et al. https://arxiv.org/abs/2510.10967 (space-constrained DQI), https://arxiv.org/abs/2611.02345 (measurement-based uncomputation). #442 paired physical locator/weight chart is promising but naïve quotient trace too costly; #438/#440 components are not full decoder replacements. Instead of another guard-only search, the next architecture must jointly change value-producing nonlinear coordinates and phase-return basis. Preserve all HMR coefficients and raw-S restoration. No adoption unless full paid gain, width/command constraints, stress repair and official verification are demonstrated.
