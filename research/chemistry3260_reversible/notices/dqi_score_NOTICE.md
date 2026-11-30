# Sources and scope

The DQI verifier in `vendor/verify_submission_dqi.py` is an unchanged copy of
the competition verifier. Its SHA-256 is
`f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65`.
The existing provenance record identifies the public mirror
https://github.com/Inzainos/quantum-circuit-compilation at commit
`457cc7423a6ef426c1655cbbfae520405efcf559`, and earlier competition-distribution
pins. This is not a fresh authenticated competition-archive download.
The supplied verifier licence is retained as `vendor/VERIFIERS_LICENSE.txt`.

`vendor/official_metric_code.py` contains the Python cell from **Kaggle
Competition Metrics, Google Quantum AI Metric**, version10, retrieved in the
earlier source audit on2026-11-26. Original notebook URL:
https://www.kaggle.com/code/metric/google-quantum-ai-metric
Original `.ipynb` SHA-256:
`df418aff0d6eff16ec341da20150255abb49b252256d6abfb253ef8d2643ac73`.
The extracted source's SHA-256 is in `score_audit.json`.

The DQI native artifact, its compiler, and inherited source work belong to
their original credited authors. This audit does not claim authorship of
that decoder. It adds a reproducible failing-input fixture, exact classical
recovery certificate, and resource tradeoff calculations.

The archived public zero-test-cut discussion was read from goodpjw2008's
**QCC | Shorter Chemistry Loaders | LB33.25906**, version27, original notebook
SHA-256`3cfeee4e4819fcb6bf7b98106896845c7aff10b2402ef371ef58ce525e507604`:
https://www.kaggle.com/code/goodpjw2008/qcc-shorter-chemistry-loaders-lb-33-25906
It documents probabilistic zero-test cuts in its b183c793 lineage. That is
context, not proof that a particular cut caused this saved failure witness.

The archived888Q architecture discussion was read from avazaku's
**Gauge-Amplitude Cycle +888-Qubit DQI**, version1, notebook SHA-256
`721ed0d429afb596652957f28d963ae84fe7135b8cb55c5bdbce3b66da477309`:
https://www.kaggle.com/code/avazaku/gauge-amplitude-cycle-888-qubit-dqi
Its description releases/recomputes individual controls around reverse
epochs; it does not establish a generic five-to-four12-bit-register rewrite.

No Kaggle job, GitHub write, competition submission, or new official DQI
PASS is performed by this audit.
