# C45 joint low/high scratch allocation — incomplete research

Baseline: `86c0abc609312096758b111f88ef4341ef098e4c` (3202 paid/pass, 128Q, existing Lean and official two-salt PASS). Parent: `34c7abab7ef880f66cab0c5e9cca7fa3d9525b89`. No main modification, merge, or Kaggle submission.

## New physical KMB prefix

| Metric | Parent prefix | New prefix |
|---|---:|---:|
| Width | 128 | 128 |
| Paid | 110 | 116 |
| High generation rank | 109 | 113 |
| Mixed products consumed | 11/96 | 13/96 |
| HMR | 21 | 21 |
| Instructions | 13974 | 14674 |

At the four saturated checkpoints, preserve the required high intersection and transfer a low scratch wire to high generation via HMR with exact CZ compensation. The best run drops low monomials in order cubic, x0*x2, x1*x2, x0*x1, consumes pairs 25 and 53 (zero-based), and grows high live rank 92 to 96 while low scratch decreases 4 to 0. All 1219 legal addresses in both directions independently replayed; address, expected partial data, expected live checkpoint, unconditional phase and all 51,198 HMR/address coefficients agree. Workspace is intentionally NOT clean. SHA256 `1363831d0b65a2c008828df2eb86293c1754454077ca3c04081cc3093fd7aa17`. PREFIX ONLY. Four checkpoint searches examined 6273 candidate quotient directions (duplicates possible), rank 113 and mixed counts 13,12,13,9. Restricted to the original low monomial basis and greedy selection.

## Fixed-cover audit and separate ordinary-bank study

At each of the four saturated checkpoints exactly one pending pair can be made ready by extending the current high span by one quotient direction, and deleting that pair releases no control rank. No 2-dimensional quotient plane can make two distinct pending pairs ready (exhaustive pair-union check). Not a global impossibility theorem. For ten ordinary banks, SHA256 of each parent KMB matches the 3202 verification record. All 820 cache generators contribute to the output. A restricted conditional-factor substitution test for each of 820 deletion choices, with a fixed affine factor and leaf output-mask compensation, found no complete deletion; 391 incident substitutions were solved before the failed gates. No new complete ordinary-bank circuit.

Research ZIP delivered separately: `GVQCC_C45_JointWidth_128Q_PREFIX_RESEARCH.zip`, 50 files, SHA256 `ad18a9956d1f5a71537b252eb0459672bbc940e7d717766a78d172648dfd5c50`. Contains source, exact receipts, KMB prefixes, licensed upstream dependencies, and ordinary-bank inputs. Not stored in this commit.

## Status

No paid reduction from the verified 3202 baseline. Full Bank 5 at 128Q not achieved. Exact 3202 coefficient NPZ not locally recovered; archived 3211-lineage angle words used. Lean, KickMix and official evaluation not rerun. This archive must not be submitted. Next structural question: redesign the mixed cover to consume multiple pairs per new quotient dimension or represent their output contributions without materializing both original control factors. A fixed cover with rank-only scheduling is insufficient at these observed checkpoints.
