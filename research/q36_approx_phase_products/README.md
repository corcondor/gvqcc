# Q36 approximate phase-product replacement (research only)

Source exact 6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4, Kaggle donor c04bf1d0. Current owner-reported score 33.47371 remains the reference; no new accepted score, no submission.

The comparison in #486 already found exact equal paid on the integrated candidates. #486's parity theorem had a Boolean equality parsing error; this branch fixes that syntax. We distinguish the local Lean witnesses from a circuit proof.

New experiment: rather than require identical rotation predicates, permit changed predicates if the exact output phase remains within the official numerical tolerance. A CCX whose target is used only in a rotation, affine updates to the target, and final HMR can be replaced by an affine update, with the signed HMR debt repaid. If a flipped rotation bit makes the error exceed tolerance, however, that row requires agreement with the original product. At fixed angles, affine replacements must solve these linear equations over GF(2).

Full 3,133,452-input replay of the actual integrated 36Q tape: no restoration or tolerance failures; min remaining error margin 58,803,256 units (2^-64 turns), sampled mean paid 1434.9917072289602. Eleven phase-only CCX sites conservatively identified. A 92,441-input/history panel was built from low inputs, critical margin rows and random inputs. All eleven have explicit contradictory linear systems even at zero extra margin, allowing a two-unit rounding slack. XOR certificates in Lean check the finite arithmetic; the replay checks that rows arise from the actual circuit. This does not exclude joint multi-site edits, changing angles, or non-affine replacement.

Additional local live-wire parity/XNOR predicate recoding: 5,036 candidates at 12 low-order rotations, on 36,427 selected inputs; 78 LP refits. Best restricted-panel margin 58,803,291.782 units, essentially the existing margin, not a certified full-domain improvement. No candidate admitted. The full local scripts and witness rows are bundled in the research archive. No use of old DQI/chemistry in place of the unavailable authenticated highest Kaggle ZIP.

References: Yang and Yuan, MBUndo (arXiv:2611.02345); competition official overview on Kaggle. Retain upstream Apache-2.0 license and attribution.
