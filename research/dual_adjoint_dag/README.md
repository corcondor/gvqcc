# Dual adjoint DAG (research only; no submission or merge)

## Bases
- 900Q q36c 3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f.
- 889Q PR583 positive candidate cf68a2ab2d9ed55c035c8f0c51575028ec608492b001d8da2cb467e2b3914c8a.
- Separate PR584 889Q candidate 4f0fcac92d0abd00f8357395f6053bd5cbf797866cd3272e17a7c625605671c7.

Whole-tape backward liveness discovered 373 (900Q) and 51 (889Q) phase-only CCX candidates. Conditional affine factoring produced 113 fewer static CCX on 900Q but did not lower paid in 1024 paired shots; reject. A new exact classical guard BDD and joint phase-adjoint pooling pass admits all 373 on 900Q; at each payment recover both original control forms and require their pairing with omitted displacement zero. Reject any displacement reaching nonlinear controls or nonlinear phase uses, or lost control forms. 889Q: 34 nonlinear-value-use, 17 lost-control; no admission. 900Q phase terms 37334 -> 1374 at 47 positions (max 61 contributions), 15152 extra classical bits, unchanged width and HMR. Candidate SHA256 691ad1d3e73f0162e8c6c7a60eae6da1f976047f8229df636294e1a484033bf8; 132187849 ops, 311873 CCX, 6716 CCZ, 318589 static paid, 80632 HMR.

Native public PyPI KickMix 1.0.0, hash-pinned official sampler source, matched input and simulator seeds, 2048 each:
900Q parent mean 316111.8466796875 -> candidate 316111.83203125 (0.0146484375 saving); both zero value/phase/mask errors, zero raw-output mismatches. Separate independent 1024 comparison -9 total paid and zero raw mismatches. Tiny realized saving; no leaderboard claim.
889Q separate existing #584 candidate newly evaluated against #583: 332972.99560546875 -> 332967.68408203125 (5.3115234375 saving); zero value/phase/mask errors and raw mismatches in both 2048-shot samples. This is a new evaluation of #584, NOT a newly generated 889Q adjoint candidate. Known inherited error cases not repaired. No native 102400/default/fresh or official leaderboard result.

Local Lean identities are NOT full compiler equivalence. New full-tape compiler, scans, diagnostics and compressed 900Q binary are archived separately. This does not claim finite-field tensor rank reduction nor cross-stage arithmetic DAG completed. Preserve original authorship and licenses. No adoption/submission/merge.