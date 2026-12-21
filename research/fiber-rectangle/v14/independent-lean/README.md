# Independent Lean verification supplement (Parts XIII–XIV)

This standalone Lean4/mathlib project reconstructs the independent proof supplement from the earlier validated source buffers. The parent manuscripts and existing formalization are upstream at commit `33ee27a105b7f9197d4e1222615d5c9c46f2de4a`; `NCV/RankXIII.lean` was copied from the pinned Part XIII commit `d0dd49ed883ff4fcaddc5057bc36d615f26390a8`. `NCV/ConverseXIV.lean` is copied unchanged from the Part XIV commit and retained to let this project build in isolation.

## What is proved
- QuarterFinite: finite nonnegative branch normalization preserving each label's expectation; actual Hermitian maximal-eigenvalue saturation and residual PSD/rank loss; row count and rank-one matrix update.
- HesseCertificate: exact kernel-checked finite arithmetic for 9 rays, 36 pair overlaps, 84 triples and 126 four-ray trace bounds in Z[ω]. This is not a proof of the entire finite-dimensional optimum.
- ReadoutConverseBridge: raw readout row subsets, residual rank/PSD, positive-branch proportionality to target rank-one rays, nonnegative label weights, support + failure rank row count, and normalized trace identity.
- EdgeNetBridge: internal finite grid net of bounded cardinality and L1 radius; deterministically propagates finite net score bounds using bounded coordinate test coefficients.
- RawRelaxationBridge: exact rank-one POVM protocols imply membership in the existing ConverseXIV.mixtureValues for eligible weighted-frame branches. For the particular model R=Fin d ⊕ Fin d, Fintype.card R=2*d.

The achieved lower bound and Hesse finite example overlap some results of the subsequently released Part XIV. The new upper-bound pieces are the raw-readout/weighted-frame conversion, exact relaxation, and internal net extension. The probabilistic construction of hard frames, generic rank-defect estimate, Gaussian concentration and Marchenko–Pastur edge remain unformalized; this does not complete the sharp universal upper bound.

## Reproduction
Use Lean 4.19.0 / mathlib4 v4.19.0 (commit c44e0c8ee63ca166450922a373c7409c5d26b00b).
```bash
lake update
lake exe cache get
lake build NCV
for f in QuarterFinite HesseCertificate ReadoutConverseBridge EdgeNetBridge RawRelaxationBridge; do
  lake env lean NCV/$f.lean
done
```

The 36 declaration audits in `audit-prior.txt` are records of actual prior type checks. The earlier cloud workspace was reset before this reconstruction; the reconstructed package is not independently recompiled unless a fresh audit is supplied. The source code logic is unchanged from each previously audited input; only the import layout and the positions of audit lines were adapted to a project package.

No user-private circuits, datasets, or credentials are included.
