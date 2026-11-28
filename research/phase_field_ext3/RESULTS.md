# Phase-field extension / residual rank99 (research only)

## Exact new local KMB receipts
Scope: four degree <=16 polynomials in GF(4096), 816 data lines, phase (-1)^[AB+CD=0], probabilistic nonzero acceptance over fresh independent ideal HMR outcomes on clean ancillas. No full Gray128 replacement/score.

| width | previous #364 paid | new paid | ops | paired/debug shots | discrepancies |
|---|---:|---:|---:|---:|---:|
| 900 | 746 | 668 | 705108 | 512 | 0 |
| 888 | 758 | 680 | 705144 | 512 | 0 |

KickMix 1.0.0; 512 additional exact checks of exposed random seeds included within the 1024 shots. New regular-file SHA256 900Q: c85f417900bfb39847bdc8dcb936840d6eee0892cd805cfb66a5844623393159; 888Q: f5cf1d4ff6df368517718532e8b5613afa00e15db916cb8f860d9e52441a5352. Executed means on local test set 657.03125 and 662.8359375. Not a measured full-task average. Previous #364 Lean CI 46196032732 passed. New exact 576 basis-pair checks and HMR/cost arithmetic are encoded in Rank99.lean; require strict CI.

## Math
Take eta^2=eta+3169 in GF(4096)[eta], basis polynomial 0x1053. The quadratic has no root in GF(4096) (all 4096 checked in Python). Choose alpha=l+h eta, l uniform; h=first nonzero of two independent 12-bit samples, default 1. Max point mass (1+2/4096)/2^24. This bounded sampler avoids base-field evaluation points without unbounded repeats. For degree <=32 nonzero residual, three independent evaluations fail with probability <= (4098/2^31)^3. 54x72 independent Toeplitz projection adds <=2^-54. Total <=6.246021449443e-17 per fixed nonzero residual, conditional on fresh independent ideal coins; not an end-to-end decoder error rate. No claim about residuals selected adaptively after observing the same coins.

alpha^2=n+h alpha with n=l^2+lh+3169h^2. In-place linear evaluation in (1,alpha) coordinates; convert linear factor masks using classical l,h; restore all coefficients. Project each rank99 product directly to Toeplitz outputs, then transpose measurement mask to repay phase. 3*2*99=594 multiplication paid rather than 672. Grouped exact zero check consumes 74 (900Q) or 86 (888Q) more static paid. Rank99 tensor uses the public thembones-milestone-generators-v2 tensor99_extension(3169) decomposition, not a newly discovered multiplication rank.

## Physical seam audit, against adopted SHA 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0
Four phase-only windows [433851854,433859275), [436920967,436932562), [436932617,436941896), [436941960,436951606). Independent exact symbolic phase tracking of first and last finds nonzero quadratic HMR debt with classical coefficients, but also genuine cubic public-mask-dependent quantum observers. Cannot replace all 42 multiplications by classical-mask Clifford corrections. #372 independently integrated direct observers, ordinary execution cost unchanged for the observer replacements, whole candidate +15.46875 normal paid vs adopted. Joint three-window affine analysis for four synthetic classical assignments finds 48 input-control directions and 36 observer directions (joint rank 84), not a universal independence result.

GF8 leaf negative result: direct cubic CCZ parity-frame rank of trace(abc) is >=6, not <=5. On GF(8)^3 over GF(2), its top polarization is trace(det), every nonzero contraction rank 6 (511/511 independently checked). If sum of five decomposable wedges, any three supports must span dimension 9, or annihilating those three leaves rank <=4. Choose first three supports coordinate blocks, fourth graph(I,I,I), fifth graph(I,P,Q); require P,Q,P+I,Q+I,P+Q invertible. Exhaust all 168^2 GL3 pairs: 576 admissible, all have a nonzero contraction of rank different from 6 (16 first failure rank4, 560 rank8). Independent C++ and Python checks. This is only an obstruction for direct CCZ parity-form decompositions, not a general reversible/measurement-assisted lower bound.

## Integration status
No new complete DQI or actual Kaggle score. No claim of reduced dense failure count. 317994 adopted base unchanged. #367 strict Lean CI failed on missing DecidableEq for the field zero test; adding an explicit instance or classical noncomputable definition is needed. #372's ten local laws passed independently. Full repair requires a physically live residual-only decision and 816Q data ABI with scratch, and must preserve all value outputs/phase. Do not merge or submit on the strength of local tests. Full compiler, four KMBs and raw receipts delivered in conversation archive. No change to other research branches.
