# Joint forward/reverse division audit (2026-12-14 JST)

Research only; no adopted new KMB, paid reduction, official verification or submission. Parent SHA256 be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d, 36Q, 1420.5 expected paid, 33 generic rotations, expected cost 59677.768456. Original circuit author Syed Asad Ali. Native zero-based indices.

## Precision and physical screening

- All 3133452 inputs, zero measurement history, independent replay of parent: zero tolerance violations, worst ratio 0.9985689384367822 at x=716.
- Fix downstream data/rotation logic and generic angles; relax the phase by permitting an arbitrary multiple of 1/8 turn per input. Omit [3866,3881): 1557 violations; omit 3867+3873: 962; omit 3873: 766; omit 3867: 87. These are phase-only necessary-condition tests, not full reversible row-deletion implementations. No claim of global impossibility.
- Current 33 phase controls fixed; floating-point full-domain LP refit gives minimum margin 3.187732738e-12 -> 3.187732836e-12 turns, essentially unchanged; no new angles adopted.
- All pairs of one of 122 forward and one of 121 reverse CCX, each replaced by affine update 0,a,b,1: 236192 candidates per measurement history, 64-input screen, zero data-restoration passes for either zero or randomized histories. Random-history independent phase evaluator disagreed with the parent on 37 inputs and was not used for phase rejection. All candidates failed the data test; broader multi-gate synthesis remains open.

## Exact joint phase quotient

Full 3133452 legal inputs and all formal measurement histories via packed Boolean decision DAG; all 98 forward carry functions c_i (b145..b242) are history-independent and have rank 98. Reverse cleanup functions r_i likewise rank 98. Three central sign coefficients g_j at cuts 7107,7201,7150 (q15) correspond to classical parity registers b475,b476,b477. Extracted all XOR fanout M and proved c_i = r_i + sum_j M_ji g_j with zero errors for all 98 directions. Central rank 3.

For physically coexisting wire products (Z/CZ features at actual times): reverse cuts 14619,16084 have feature rank 776, residual quotient rank 95, kernel 3; adding split 15188 yields rank 974, residual rank 87, kernel 11. Midpoint alone: feature rank 436, quotient rank 96, kernel 2. All eleven kernel combinations explicitly expressed as sums of same-time features. Eight additional independent transportable directions. In a looser mathematical model allowing cross-time products, quotient rank 86 -> 80; do not confuse these with realizable physical feature ranks.

Example exact identity: r187+r195+r203 = (q10+q16+q21+q34+q35)@14619 + q32@15188 + (q22+q32)@16084. All identities on original path; do not assert paid reduction from phase-basis change alone. Actual classical rebasing KMB and changed arithmetic are not yet generated.

## Decision

Continue paired forward/reverse redesign by treating the phase equations jointly rather than freezing 98 intermediate carry definitions. Straight row omission and paired single-gate replacements failed; nonlinear multi-direction redesign remains open. Parallel 34Q route merits a strict full-cost comparison: at unchanged non-paid equivalent overhead 237.2157904444, 34Q can beat parent with paid <1518.0126936; not necessary to retain 1420.5 paid. This is conditional arithmetic, not a 34Q implementation result.

Archive: invsqrt36_joint_division_phase_20261214.zip, 20 entries, 27308 bytes, SHA256 4d2754e40bc26e590765a96d678e0ec8fa91a61eed74cb8a3a00e279f5d2ade3. Includes replay/screening/quotient code, full certificates, logs and dependencies. ZIP is a conversation artifact, not uploaded to GitHub. No official candidate verification.
