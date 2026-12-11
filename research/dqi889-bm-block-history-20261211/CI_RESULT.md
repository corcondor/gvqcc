# Verified CI result
Commit tested: ab1c3499df815ea4719042ab9000802a9a5234dc
Run: https://github.com/corcondor/gvqcc/actions/runs/48698933323
Both jobs completed successfully.
- Lean job 149693264390: Lean 4.35.0, warnings as errors, exact source archive hash checked, no forbidden axioms in proof reports. All 10 local lemmas elaborated: gap_lt_shift, balance_keep, balance_replace, prior_recurrence_band, low_history, triangular_unique, threshold_step, tower_exponent, local_budget, guard_budget. The polynomial factorization in low_history is a hypothesis, not whole-decoder verification.
- Replay job 149693265081: independent CPU reference and C++ replay reproduced all five KMB SHA256 hashes and original zero-error local receipts. 7936 lane-circuit executions (7679 valid quotients and 257 excluded zero-denominator restore-only tests). This is not native KickMix or official DQI validation.
- Generated KMBs, fixtures and receipts: https://github.com/corcondor/gvqcc/actions/runs/48698933323/artifacts/16480685528 (Actions retention applies). Reconstruct from committed sources at any time.
- Proof log: https://github.com/corcondor/gvqcc/actions/runs/48698933323/artifacts/16479899060
Session ZIP GVQCC_BM_BLOCK_HISTORY_889Q_RESEARCH.zip, SHA256 fdf9f86a680c62e4a3d7f98ec35f5b4cab8b757b32986a6a3a72792b091b5b20. Full DQI candidate not produced. No competition submission or merge.
