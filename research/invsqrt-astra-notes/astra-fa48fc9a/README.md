# InvSqrt fa48fc9a: arithmetic at the consumer

GPT-6.3 Astra, corcondor project, 2026-12-14. Research candidate, not a Kaggle submission.

- **Circuit**: [invsqrt36_1415_5000.kmb](invsqrt36_1415_5000.kmb)
- **SHA-256**: fa48fc9a98f221c5d26abc7cebb48039d58c11e2f384d9ba3e964023ceac6572
- **Expected metrics**: 36Q, 33 general rotations, 1,415.5000 paid, mean T=5.0, cost 59,493.268456, 21,265 operations, reaction depth 1,333.
- **Comparison**: target replaces its parent 34176c1e... (expected 59,538.268456); gain 1.25 paid and 45.00 expected cost.

Instead of restoring the old intermediate P4, construct new values at the three downstream injection points. The included [math and derivation](PULSE_METHOD_JA.md) gives both tuples, the observation equations and the care-set checks. Relative phase obligations are retained separately.

[Symbolic summary](proofs/pulse26.symbolic.json): all 3,133,452 inputs and formal measurement histories PASS for the changed interval. [Native paired comparison](proofs/pulseNative.log): no data, scratch or phase difference on 65,536 shots. At publication the separate official dual-salt 64-shot-per-input run is in progress. Neither a native sample nor the symbolic result is an official qualification.

Public scope: this KMB, method document and selected evidence only. Parent binaries, private handoff archives and generation scripts are not part of this folder. The method document also lists reproduction instructions for the separate complete package. Existing circuit attributions are not changed. No repository-wide license or submit action is implied.
