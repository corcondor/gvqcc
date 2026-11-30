# Fixed-angle DFTHC admission screen — research, not submission

Stacked on the exact #399 audit commit 7bc216dd5ced7d90c217256fe3f6b0a089f977c8. Sources: GVQCC_Chemistry_Probabilistic_Joint_Transport_RESEARCH.zip and GVQCC_Chemistry_Exact_Admission_Audit.zip. Retain the verified V112 production baseline.

## Mathematical necessary condition
In orthonormally weighted symmetric-pair coordinates, let X contain the 414 baseline DFTHC factors (9 blocks, 46 channels), and let Q be an orthonormal basis for the candidate's 1143 two-body orbital projectors. P=QQ^T. Allow every candidate factor to use the entire projector span, ignoring its actual block restriction. Thus any refitted Gram G' satisfies G'=PG'P. For baseline G0=X^T X,
d=||G0-PG0P||_F is the relaxed distance. Set Y=XP, Z=X(I-P); d^2=||Z^TZ||_F^2+2 tr((YY^T)(ZZ^T)). With the same fixed shifts and a baseline two-body error <=0.020 Ha, the triangle inequality gives candidate error >=max(0,d-0.020). QR is floating-point (not a rigorous interval-certified lower bound); residual and orthogonality checks are near 1e-15, margins are millihartree-scale.

| candidate | changed rows | d (Ha) | lower bound (Ha) | independent numerical error_1/error_2 (Ha) |
|---|---:|---:|---:|---|
| weighted | 77 | 0.052616743791266456 | 0.03261674379126646 | 1.63937093895589 / 0.24293597989011292 |
| central | 93 | 0.06193679276434144 | 0.04193679276434144 | 1.3835945660762223 / 0.2484727208967347 |

Screened 20 shortlisted archived proposals (10 each), all lower bounds above the 0.020 limit, best per method as above. Weighted proposals were replayed in memory, not emitted as a new family. Central angle tables reconstructed from their recorded residual masks, not compiled into KMB. No coefficient refit or official verifier was run.

Exact integer magnitude-care screen: for active branches, preserve cos^2(theta) iff angle words modulo 64 agree up to negation. Permit any later sign compensation and solve the fixed invariant/product dictionary over magnitude-sensitive rows. 779 single-product deletions across 10 supported banks, zero solutions. All other-dictionary ranks remained full. Five banks have non-invariant factors and were not covered by this deletion test. Not a lower bound on arbitrary joint synthesis.

Independent serialized replay of the original baseline, weighted, central, and previously recovered exact-closure family: 36,570 reachable endpoint transitions and 3,671,628 HMR coefficient-address checks per family, zero discrepancies relative to each family's own angle table. Exact closure uses the same NPZ hash and 299652 vs 299691 instructions, same 3263 static paid, 128 loader Q. No new paid or official score reduction. Changed-angle candidates are rejected despite their 3262 static paid. The original V112 remains the submission baseline; exact closure is a research-only cost-neutral reference. Do not merge or submit.

## Reproduction
Extract the probabilistic archive as candidates/ beside refit_screen.py. Copy shortlist_refit.py and magnitude_care.py to candidates/. Run with NumPy, SciPy:
  OPENBLAS_NUM_THREADS=4 python refit_screen.py
  cd candidates && OPENBLAS_NUM_THREADS=4 python shortlist_refit.py
  OPENBLAS_NUM_THREADS=1 python magnitude_care.py

No raw angle table, private fixture, KMB, or reference Hamiltonian is committed. No new Lean or native KickMix execution (the inherited #399 Lean job is not a proof of this numerical test). No Kaggle action or production change.
