# Causal HMR parity code (research only)
Exact #488 4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e, 36Q, 1751 static paid, 1584 HMR. Owner-reported Kaggle LB 33.47371 remains the comparator. #490 authentication check failed; #491–493 have no accepted improvement. Do not substitute DQI or chemistry.

New architecture: use reversible chart (a,b)->(a xor b,b), coherently erase b, measure parity, and generate both old outcomes from one fresh coin. For equal outcomes the phase is m*(a xor b); for opposite outcomes add deterministic Z on b before erasing. This is a physical coherent erasure obligation, never coin fixing or postselection. Gross equal-parity saving is (C01+C10-C00-C11)/4. Condition on existing causal history to restrict erasure to favorable branches.

Locally executed both parity_scan.py and conditional.py on the exact full tape:
- 451 distinct pairs in paid guard support (including zero interaction); 218 causally postponable unconditional HMR pairs within 256 operations.
- Only one nonzero parity budget: 23924/23925, 3/8 gross. No one-paid-positive unconditional pair.
- 16,384 and 32,768 panels: no affine erasure.
- Conditional budget depends on one earlier coin; one available predicate, 3 distinct nonzero branches including unconditional. No affine erasure on 32,768 and independent 131,072 lane panels including low-x samples.
- These are bounded screens. No replacement KMB, paid gain, official score or global lower bound. Exact expected paid 1435 remains unchanged.
- CI audit reconstructs #488 and reproduces pair scan plus all three conditional branches on each of four panels; seven local Lean laws, not a full-circuit equivalence proof.

Competitor evidence checked Dec 1: Acceleratorer/quantum-circuit-compilation-clean evals/2026-12-01-exp107-frontier-screen.json reports Cat with 2 Qubits 34.95734, public atlas v44 DQI 900Q 305.034B, rank-one-equivalent DQI gate 257.362B (not actual leader component cost). Their exp089 QV2 Matt Liston Apache-2.0 source rebuild: 889Q, 333238.013 mean T, 3 value errors, 317.509B; no full donor adoption. Rithvik exp102 327945.969 mean T and 309.449B; no donor adoption. Khattar/Gidney, Quantum 9,1752 (2025), https://quantum-journal.org/papers/q-2025-05-21-1752/ motivates conditional-clean coordinates. Neither competitor archive retrieved, no actual competitor code transferred. Preserve upstream Apache-2.0 NOTICE and license. No merge or submission.
