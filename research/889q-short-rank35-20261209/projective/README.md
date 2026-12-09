# Finite projective completion of the 889Q rank-34-to-35 donor

This source reproduces the canonical KMB with SHA-256 `897879ff1693d17ebe75da243bc9c29d5f0ce4a1eb53610e38b5092cb3558e34`. It accepts the same raw 70 syndrome words and 4,095 public mask words as donor `47ccab24`. It has 889 qubits, 84,592 classical bits and 60,860,468 instructions.

At each of two evaluation points, the 33 live heads determine a projective transformation T over GF(4096). The new row propagates a finite input through T, explicitly distinguishing infinity from finite zero. It computes the omitted point T(∞) from the heads, exchanges T(∞) with infinity, and removes its reference word and both flags before entering the existing donor center. The resulting permutation on the finite word agrees with T wherever T is finite. Its inverse is the same finite completion for the reversed row. At a genuine final pole this implementation supplies T(∞) to the finite downstream ABI. The downstream phase in that exceptional case requires separate verification.

## Reproduction

Use Python 3.12, NumPy, zstandard and the native KickMix 1.0.0 wheel from the benchmark. Start with the standalone recovered `47ccab24` donor. Its complete canonical SHA-256 is pinned in `rebuild.py`. The original donor can also be built from the archived `GVQCC_889Q_4f9ac93c_reproduction.zip` by extracting it and running `python phase/splice_fixed.py donor-47cc.kmb.zst` in the extracted directory. That archive includes the compiled degree-34 and degree-35 base KMBs.

```sh
mkdir -p build
python projective.py build
python rebuild.py donor-47cc.kmb.zst build/projective-row-pair.kmb build/donor-8978.kmb.zst
python test_projective.py
python rank_boundary.py donor-47cc.kmb.zst build/boundary-47cc.json
python rank_boundary.py build/donor-8978.kmb.zst build/boundary-8978.json
```

The row pair SHA-256 is `c11efda4029e4dd939d8008b0a89521425a0a1ee94c9ca6e12a67815bd01c4f1`. The standalone splicer validates both input digests and the output digest, including every metadata and operand byte. It requires approximately 520 MB of temporary disk space. The eight source modules under `vendor/` implement upstream finite-field arithmetic and clear auxiliary qubits. Their original copyright notices are preserved. The 33 field factors for each row are the evaluations of the upstream slot quadratics at the two fixed field points 2220 and 19.

## Native fixed-input results

The 256-input panel contains 64 cases in each of four groups. Two groups form disjoint weight-34 and weight-35 pairs with the same first 68 moments. A third group has 35 unknown support points and the first 34 moments zero. The fourth samples weight-35 inputs with a deliberately singular leading 34×34 Hankel matrix. All positions come from indices 70 through 4,094. The independent signed-phase oracle computes the mask dot product directly from the sampled support and nonzero amplitudes.

| Measurement seed | Phase misses, 47cc → 8978 | Mean paid, 47cc → 8978 |
|---|---:|---:|
| 20261209042 | 1 → 0 | 347,939.32 → 519,634.57 |
| 20261209043 | 1 → 0 | 347,939.93 → 519,630.39 |

Both seeds reproduced lane 195 as the original error and confirmed its correction. Both circuits restored the syndrome, workspace and public mask on every panel lane. The local row test additionally checks finite endpoints, exact final poles, exact final zeros and interior zeros using independent homogeneous matrix arithmetic. It verifies both the forward values and marked forward/return phase. The receipts include the input digest, measurement seeds, native binary digest, costs and individual failure indices. These are donor tests with a fixed fixture. The 285,000 paid target remains unmet.
