# q35 tensor decoder: research only, NOT ADOPTED

Original builder: Syed Asad Ali (Kaggle syed3000), VQCC own-circuit portfolio, Copyright 2026 Syed Asad Ali. Apache-2.0. Research derived from the exact owner-provided parent. Retain original full NOTICE and LICENSE with all circuit redistributions. No circuit binary is published by this branch.

Pinned 36Q parent SHA256 96fe0589dee363634dbe86be5ba2e7d7be2cdb6052b2f368ccff5c84d5507601 (1432.25 expected paid). Previous rebuilt 1485.5 (63 paid decoder) SHA256 8bcd4be9ebc26dd4b03e013d65a97ebaddf096f7c09ac1b360f26c48dfe22afd.

Actual complete 36Q candidate SHA256 4f607e1fa731742fbe95fba05ec136a02f6aac4a77a3bc4c8f73117480d0b77e, 34371 instructions, 1455.5 exact expected paid, 1212 expected HMR. Restoration decoder 63 -> 33 expected paid, 200 instructions. Same 13 adaptive rows, each 10.25 -> 9.5. Candidate remains +23.25 paid vs actual parent. NOT a score improvement. No adoption, merge or submission.

New method: 191-care-word partial Boolean matrix completion, rank-factor basis changes and joint completion changes; physical direct canonical 4-input ANF factors (one cubic/quartic affine product plus quadratic decomposition), CCZ phase payment and HMR cleanup. 380 completed tensor trials, 32 refinement trials, 412 direct phase evaluations. Extra exact cost refinement timed out without a better witness. The accompanying chat ZIP contains Python emitters, full parent and candidate KMB, notices, exact BDD/ANF proof receipts, search logs and independent replays; raw KMB is not copied into the public repo.

Symbolic local proof: all arbitrary boundary data with clean scratch and all local HMR outcomes for all 13 rows; decoder matches the 191 care words and leaves scratch restored with zero net sign for all local HMR histories. Care reachability verified on all legal inputs in two histories, not a proof for arbitrary global measurement histories.

Independent full-tape Python replay: 3,133,452 x each, seeds 17 and 31; no parent/child restoration, sign, rotation predicate or value differences, worst error/tolerance 0.9985689384263489, zero tolerance failures. Executed mean paid 1455.4965852357082 and 1455.5015037728358. Native KickMix and official 64-shot verification unavailable locally; do not infer PASS. Lean workflow checks concrete decoder/factor table only; check actual CI status.

