# FeMoCo ANGLE: nonuniform dense/sparse factors in one shared QROM

## Result (research-only, not adopted)

15 replacement angle KMBs were generated from the exact 33.71 v2 FeMoCo words.
The mixed family passed the organizer's local verifier on both standard and
notebook-verification salts (78,016 shots each). It is worse than v2 on the
scored metric. No Kaggle submission, leaderboard result, or merge.

| Actual family | ANGLE peak Q | ANGLE Toffoli / pass | Full Toffoli / Q | Chemistry cost |
|---|---:|---:|---:|---:|
| Exact v2 parent | 128 | 3,185 | 12,792 / 405 | 242,778,329.13144565 |
| Dense control (both salts PASS) | 126 | 4,490 | 15,402 / 405 | 292,313,307.16717684 |
| Mixed exact (both salts PASS) | 126 | 4,538 | 15,498 / 405 | 294,135,283.37078995 |
| All-sparse control (emission only) | 126 | 7,109 | not measured | not measured |

Ten banks used true sparse and dense sharing. The other five had no sparse
lane under the tested threshold, so only the dense path is used. No runtime
approximation, selection on verifier input, or alternate Hamiltonian is used.
Full Q remains 405 because separate state preparation's scratch dominates.
All verified families use exactly the same Givens angles, coefficients, tree,
and lambda_eff = 46.86152787070732. The mixed experiment is +21.153846% in total
chemistry cost; reorganizing the existing low-support channels is not enough.
With parent lambda/Q fixed, a 3% chemistry saving requires at most 2,993 ANGLE
Toffoli per pass (6,422 non-ANGLE Toffolis, with two ANGLE passes).

## Why this competition-compatible adaptation

In [Losey et al., arXiv:2611.05603](https://arxiv.org/abs/2611.05603), sparsity
and rank vary across Cholesky tensors. Loading sparse-index data and dense
rotation-angle data separately costs more than a single packed table, and
unpacking can offset the gain. That paper's mixed DF/SPSF block encoding is
not directly priced by the [competition evaluator](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/overview):
the competition expects DFTHC-SOS tensor and Givens-tree data together with
the sequence of ANGLE difference XOR oracles; other block-encoding pieces are
priced analytically. [Rules](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/rules).

This pilot adapts the shared-memory principle *inside* that prescribed format.
Each batch's difference word is split into low/high GF(2) ANF features. Dense
lanes use rank-paired products. Joint sparse lanes use rank factorization of
each low-coordinate slice across high features and output directions. Products
with equal output parity can share one paid CCX via polar pairing: combine
the two cross terms and cancel the pure-low / pure-high terms. Both forms use
one 80-qubit shared feature cache. Cleaner verification is possible because
output wires are not borrowed as clean scratch. This is not a classical
reoptimization of the decomposition itself, and the result does not bound
all mixed DFTHC fitting strategies.

The native compiler emitter is the preceding local tensor-QROM emitter,
which follows mrmeows' Apache-2.0 cached monomial and measurement-based
erasure design; its original credit and lineage are retained in the source.
See user's [prior #17](https://github.com/corcondor/gvqcc/pull/17) and
[#18](https://github.com/corcondor/gvqcc/pull/18) for previous native exact
synthesis and joint FeMoCo angle/physics experiments, and
[Maoxin's coded-word Kaggle notebook](https://www.kaggle.com/code/maoxin123/qcc-v27-4038-toffoli-coded-word-chemistry)
for an earlier public use of structured low-degree word bits.

## Bytes and verification

- [Mixed family archive](mixed_15_kmb.tar.zst), SHA-256
  `587e72ee8312bef8b2f61d4a8a8823fc6942eec460cf48e4e58d6554e8fa3d86`.
  Extract: `zstd -dc mixed_15_kmb.tar.zst | tar -xf -`.
  The raw 15 individual KMB hashes are in [mixed_receipt.json](mixed_receipt.json).
- Exact parent file `submission.npz` SHA-256
  `b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0`.
  Unmodified in this work. Parent combined chemistry digest starts
  `ab77197fd5013b66cd2f599f9a71179fc00e8f5f940faff324dba95735dd508a`.
- Verified mixed family digest
  `80cea925c37703a9c8976d6a23261b1ea724dcba093097f8a43ef304d5ed233b`.
- Independent binary interpretation: 15 × 1,219 legal addresses, arbitrary
  35-bit target via exact linear maps, unchanged address, zero workspace,
  and every symbolic HMR coin phase coefficient zero. Separate native
  official hard-physics/width checks performed from the full ordered family.
- [candidate.py](candidate.py) and [pilot_receipt.json](pilot_receipt.json)
  give dense and sparse controls, actual costs, and hashes. With Python 3.12,
  organizer dfthcsos modules and bundled data on PYTHONPATH, native KickMix
  1.0.0 available, run
  `python variant.py --parent /path/to/pinned-v2/dfthcsos --out output`.
