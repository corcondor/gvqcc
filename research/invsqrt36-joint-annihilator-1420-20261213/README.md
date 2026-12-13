# InvSqrt: joint annihilator + time-domain phase quotient (research, not adoption)

Original builder: Syed Asad Ali. Preserve the included upstream Apache-2.0 LICENSE and NOTICE.
Exact user-provided parent: `parent.kmb`, SHA-256
`be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d`, 36Q / 20,551 ops / expected 1,420.5000 paid / 33 general rotations. User receipt expected cost 59,677.768456. The parent is stored as its actual verified bytes, not merely a similar older tape. The compressed delta is an independent reproducibility path from pinned 6c870e0 early36.kmb, with all 18 copy-run fingerprints matched and final SHA-256 reconstructed exactly.

## New equations, on actual native zero-based indices
At 13566 the live state contains p2=q7, p3=q30, a=q14. Existing A=q30+q19+q8, B=q7+q8+q2. At 13575 p4=q9=A B. At 13588 Y9=q7=q11(q8+p4). The HMR at 13588 creates b1384, then [13589,13615) conditionally recomputes p2 (0.5 expected paid), cancels phase and resets q9. b2134 is private to this removed block.

Do not force p4 itself. Jointly solve R=L U and Y9=M(R+H)+J, where L,U are live affine directions before p2 erasure, M,H,J are survivor affine forms (excluding q7/p2 and q9/R). R must lie in the time-dependent Z/CZ phase span Q available after HMR. For fixed L, solve ker(rem_Q(L*Vpre)); quotient this kernel's image by the survivor affine space V. For fixed M, solve rem_{V+M V}(M R)=rem_{V+M V}(Y9). The quotient allows independent synthesis of the two products and changes both their definitions, rather than extending a fixed-product window or requiring a fixed G6 function. Search across all 4095 first-factor directions on a 12-generator local span, arbitrary affine second factor on actual live wires, and variable M. This is not a global lower bound.

## Locally reproduced evidence (before CI)
- Direct temporal phase dictionary: 58 cuts, rank 1005; 34 Clifford terms fit 16,384 sampled rows. Exact 3,133,452-input replay found **11 exceptions**: 111482, 445928, 478646, 1344791, 1478238, 1517525, 1596090, 1783712, 1914584, 2027183, 2142999. Every one has q11=0 and p4=0. Thus these errors are invisible to Y9 but NOT automatically invisible to HMR phase. No adoption.
- With all 11 counterexamples added, 58-cut and 208-cut (rank 2097) phase dictionaries had no fixed observer-product solution in the screened 4095 directions. Joint two-product linear solve: 81,900 (L,M) systems for each dictionary (20 M choices); none solved. These were sample-space exclusions, not a general impossibility.
- Additional restricted tests: free p3 HMR with 4095 directions, p3 gauge preserving old nonfree debt, direct Y9 single product, joint P1/P11 cubic correction over 651 factor planes, and 4D measurement-basis flag search (58 phase bases, 33 DP states) found no witness under their respective models. These are separate restricted tests; do not call them whole-circuit lower bounds.
- Expanded quotient search: 2049 distinct nonzero R spaces on the 208-cut chart; the local run reached M support size 1 (20,490 quotient/M pairs) without a witness before timeout. The CI extends M support and records actual completion/timeout. The local whole-suffix temporal dictionary attempt timed out near native 15264; do not report it as closed.
- No new accepted KMB, official score or competition upload as of this commit. A valid two-product rewrite would save at least 0.5 expected paid (36Q cost delta -18 at identical rotation precision), not a measured result.

## Reproduce
`python -m pip install numpy==2.2.6`; `python joint_search.py --regression-only`; `python joint_search.py --stop 14500 --m-support 3`.
The workflow retrieves pinned official verifier and guard auditor, verifies the exact parent, runs regression and quotient synthesis. CEGIS rejects any full-domain counterexample. A candidate is emitted only after full-domain ANF over independent HMR histories, checking the phase equality, output and local reset. If a KMB is emitted, the workflow runs official both salts, 64 shots/x; all receipts and KMB are uploaded as artifacts. Sample cut independence is only a screening filter. No automatic merge, adoption, Kaggle submission, or promotion of a failed witness.

The initial regression and local results are preserved in local_evidence.json. The candidate generator and extended quotient solver are new CI code, not claimed to have passed until the actual workflow receipt.
