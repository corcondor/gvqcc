# Rebuild the C44 row 630 result

Supply the preceding joint-entry precision parent with NPZ SHA-256 `9c40b7f01224fcc33550e311432eef8dbd474a8e4b929b7fdc269450ebedad3c`. The parent directory includes its 15 ANGLE KMB files. Keep its LICENSE and NOTICE files with redistributed artifacts.

With NumPy and the official dfthcsos package on PYTHONPATH, run each command from this directory. Both commands were tested and reproduced all 16 SHA-256 pins. Each destination must be a new directory.

```bash
OPENBLAS_NUM_THREADS=1 python rebuild.py /path/to/input_precision_3225 rebuilt --variant gauge
OPENBLAS_NUM_THREADS=1 python rebuild.py /path/to/input_precision_3225 rebuilt_raw --variant raw --emit-seed
```

The three source control masks are indices 248, 250, 251 in the earlier `joint2_physics/union.json` archive. All act on control 4 of the same multiply at bank 12, instruction 31744 (zero based). Control 31 stays fixed. XOR-composing the masks leaves exactly one new control computation and its inverse. This flips bit 2 of angle words 60, 65, and 70 in row 630. Their old values 126, 0, and 22 become 122, 4, and 18. All other physical angle words are unchanged. The official evaluator reads these words from the real KMB files.

The bank rewrite plus the original parent coefficients gives one- and two-body residuals 20.08122823 and 20.55510912 mHa. Refit all nine rank-44 factors on the one-body boundary to obtain 19.99999990 and 20.55539126 mHa. For the refit, reconstruct U from the new words, retain the parent's W and H2_I as the seed, supply the official FCIDUMP and fixed shifts on PYTHONPATH, and run the following commands.

```bash
export OPENBLAS_NUM_THREADS=1
python build_reference.py /path/to/parent/submission.npz ref.npz
python refit_release.py rebuilt_raw/seed630.npz ref.npz rebuilt_raw/seed630.npz 7 fit 140
```

`raw_to_gauge.npz` stores nine numerical orthogonal changes of factor coordinates. Right-multiplying W and H2_I by the same group rotation preserves the group Gram and the contracted one-body field. The measured effective normalization drops from 49.30117941 to 49.15885146. The released gauge uses an orthogonal Procrustes alignment to the previous low-normalization C44 coefficients and then a Cayley optimization of the absolute coefficient sums. `*_coefficients.npz` pin both actual fitted coefficient sets. Floating-point matrix multiplication, least-squares extraction of the rotations, solver iterations and compressed serialization can vary by runtime. `pins.json` identifies the replays tested on this runtime.

The previous changed two-body dictionary at row 934 reported 20.56056657 mHa. The unmodified R9 physical parent reports 20.54783428 mHa. Both row 630 coefficient sets fail the official two-body accuracy threshold. The two salted KickMix runs used 78,016 shots each, matched every angle word, and reported no eligible official score. The angle tapes use 3,225 paid gates and 128 qubits. The exact circuit check covers 36,570 transitions and 3,761,834 phase/address checks.

## Replicate the finite-code physics screen

The 783 charts in `search/full_local.json` store physical word-mask generators and their source indices. They were obtained by localizing the prior 54,589 generator set modulo the previously defined sign and dead-subtree gauge. The search applies the word XOR first and computes the 75 actual Givens rotations. It ranks candidate projectors by their overlap with the original orbital. Of the row charts, 725 were enumerated completely. For the 58 larger charts, the seeded sampler tried 131,071 coefficients per row with replacement. Across all rows, 12,583,515 masks were evaluated. The per-row shortlist contains 23,012 distinct nontrivial masks, and the fixed-coefficient finite Hamiltonian calculation scored 3,549 items. These counts refer to the search code and its filter, not a proof of a global minimum.

```bash
g++ -O3 -std=c++17 -fPIC -shared search/angle_orbit.cpp -o search/angle_orbit.so
OPENBLAS_NUM_THREADS=1 python search/search_full_code.py /path/to/parent/submission.npz ref.npz search/full_local.json search_result.json --cap 17 --keep 48
OPENBLAS_NUM_THREADS=1 python search/pair_gram.py /path/to/parent/submission.npz ref.npz search/previous_200.json pair_result.json
```

The second script tests distinct-row pairs among the 200 previously retained masks. The exact two-body response includes the mixed term when both modified rows contribute to the same factor group. It tests 19,730 pairs and compares the 60 best against explicit full 2,926-dimensional reconstruction. None improves the parent with coefficients held fixed.

## Transport the group rows at the entry bank

The additional physical layout sends address `i` to `i XOR ((i >> 4) & 1)`. A CNOT from selection bit 4 to bit 0 before and after each bank implements this involution. It moves 608 rows while preserving the head and each group as sets. Moving W and U with their rows leaves the physical Hamiltonian and normalization invariant. Bank 0 loads 3,004 different word entries in this realization, and the physical orbital intervention moves to row 631. The additional cost is two CNOTs per bank. No paid gate is added. With `verify_native_extended.py` from the parent verification kit available on PYTHONPATH, build it from the gauge variant as follows.

```bash
python permute_group.py rebuilt/submission.npz permuted.npz 1 16 0
PYTHONPATH=.:/path/to/parent/src python conjugate.py rebuilt permuted.npz joint_layout 1 16 0
```
