# Joint output-kernel transport — chemistry 3262.0 (research only)

Stacked on #401 (commit b7fae767a8ed91403902a079767cbda9c7db00f0). This does not alter main, submit to Kaggle, or claim a new paid/score saving. Only sources and aggregate receipts are committed.

## Exact criterion
For a common invariant affine space E of functions on the tagged legal states, define
L((b_i)) = sum_i c_i ⊗ [a_i b_i] in the vector output quotient, where brackets mean modulo E.
The right-factor coordinate group is represented by a basis of [a_i E], with the old product first.
A group can be removed exactly iff a kernel vector projects to its old product coordinate. The other groups may simultaneously move outside the old individual product spans. An affine output remainder is restored for free by a reversible change of frame if the required boundary frame is independent.

JointOutputKernel.lean proves the abstract additive-kernel projection criterion, term and list transport and phase pullback. These are local algebra laws, not a formalized KMB parser or full quantum-channel proof.

## Actual all-bank experiment
All 15 measured-free common-chart terminal intervals of the pinned 3262.0 family, 1425 paid gates: 146136 joint matrix columns and rank 146136 in total (per-bank exact elimination, each rank equals its own column count). Thus the fixed original left orientation and fixed output directions admit no further right-factor joint deletion. This does not rule out changing the left factors or output directions.

There are 446 three-term and 4493 four-term output-direction relations. 8951 distinct relevant pair sums were symplectically decomposed, with no rank-two quadratic pairs and no admitted pivot deletion. These are results in the formal common-coordinate quadratic model, not an unrestricted care-set lower bound.

## Reproduction
Use the saved GVQCC_Chemistry_3262_ConditionalBridge_128Q_RESEARCH.zip as the exact parent (SHA256 in receipt.json), and GVQCC_Chemistry_3262_Joint_Quotient_Tensor_Research.zip as the source dependency bundle. The new source bundle contains both scripts, their raw receipts, and prior dependencies. Extract that bundle, make base/dfthcsos point at the parent dfthcsos folder, then run:
- python joint_fixed_left.py 0,1,6,2,8,14,3,4,5,7,9,10,11,12,13 0
- python output_circuit_scan.py

Python 3.11+ / NumPy; no access to the Internet is needed for the numerical audit. Start with a clean receipt file. The scripts use the archived Apache-2.0 codec and its attribution from the source bundle. No binary, NPZ, or private reference data is in this PR. No new chemistry circuit, KickMix official 78016-shot validation, or score. The unchanged 3262.0 research family remains subject to its prior official verification gate.

## Cross-task boundary
The abstract theorem also applies over characteristic two to projected finite-field bilinear outputs and to HMR phase pullbacks. Applying it to DQI requires the physical 316k lineage seam and all output/phase/ancilla/public-mask constraints. Applying it to InvSqrt requires the legal-input and rotation/phase contract. Neither full task has been modified here.
