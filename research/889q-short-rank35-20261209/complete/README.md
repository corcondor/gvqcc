# Complete 889-qubit circuit reconstruction and Native regression

The complete circuit with SHA-256 `91838a366180e8dc4e94c659347460e5b1449ae6f09bcdda9b808082e601fbeb` uses 889 qubits, 356,022 classical bits and 229,804,686 instructions. It selects the physical D35 dense arm and embeds the two-point projective rank-completion donor in the short branch. The raw KMB SHA-256 identifies the complete decompressed circuit.

The two input KMBs must be Zstandard-compressed. The builder accepts the full `61c77130` or `4f9ac93c` parent. The second input is the independently built physical `897879ff` donor. A prebuilt `47ccab24` donor instead reconstructs the earlier `3123840d` candidate for comparing errors. Each known parent, donor and output has a pinned raw SHA-256. The program checks all three and the public register metadata before publishing its output.

```sh
python -m pip install numpy zstandard
python build_complete.py 4f9ac93c.kmb.zst 897879ff.kmb.zst 91838a36.kmb.zst \
  --parent-sha 4f9ac93cede867f5d08be4a245b5293bce9cf9291884832b6bcdccba31ca9162 \
  --donor-sha 897879ff1693d17ebe75da243bc9c29d5f0ce4a1eb53610e38b5092cb3558e34 \
  --receipt built.json
```

The build retains the D34/D35 shared prefix and suffix. It removes the D34-only middle and both branch-selection scopes, preserving the existing flag toggle and D35 middle. The short arm replaces the original projected phase together with its correction. The new donor receives the original syndrome and public mask in reversed coordinates, and its private classical bits occupy a separate bank.

The historical `3123840d` candidate passed the six matched batches in `paired-smoke.json`. Two additional candidate-specific official batches expose distinct weight-35 phase failures on its short arm. Both witnesses in `official-counterexamples.json` contain the original full-batch data and measurement seeds and an independent input hash. The matched paid counts exceed 285,000. These snapshots do not constitute a completed two-salt certification.

Native replay requires Linux x86-64, CPython 3.12, Native KickMix 1.0.0, SciPy, NumPy, Python zstandard, the zstd command and a C compiler with libzstd. Run from this directory. The scorer uses the pinned upstream verifier and CPU Native KickMix. It checks full native KMB reserialization, hashes every historical input and saves raw phase, scored phase, syndrome, workspace, public mask and paid observations.

```sh
python run_native.py 91838a36.kmb.zst \
  91838a366180e8dc4e94c659347460e5b1449ae6f09bcdda9b808082e601fbeb \
  results --scratch /tmp
```

This command replays the two failed 312 batches on the target KMB and evaluates the first candidate-specific 256-shot batch for each official salt. It uses a constant historical seed pair for each matched batch, and the candidate's SHA to derive the fresh seeds. The official acceptance populations each contain 400 batches.

To execute and audit all 204,800 official shots, add `--both-salts` and choose a separate output directory. The optional `--workers` argument controls concurrent native batches. The evaluator saves completed batches and verifies exact seeds when resuming.
