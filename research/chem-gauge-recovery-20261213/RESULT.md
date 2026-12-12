# CI results — 49041820496

Both jobs completed successfully; neither found a paid-reducing candidate. This is an experiment completion, not an official verifier PASS or score gain. The original 3185 paid/pass family is unchanged.

- [CI run](https://github.com/corcondor/gvqcc/actions/runs/49041820496)
- [Deletion control artifact](https://github.com/corcondor/gvqcc/actions/runs/49041820496/artifacts/16645127026)
- [Fanout artifact](https://github.com/corcondor/gvqcc/actions/runs/49041820496/artifacts/16644924693)

Both receipts and complete search logs are permanently retained in `ci_receipts.json.gz`. SHA-256: `bc5f53346717fce42ef868c5955235a101a240ece25ca0668e72f1623fe36dd5`. Decode via `gzip -dc ci_receipts.json.gz`. Full original receipts remain in the CI artifacts; the gzip contains their parsed JSON and logs.

| Mode | Variables | Final sample | Final rank | Paid gain |
|---|---:|---:|---:|---:|
| Deletion + affine | 7691 | 127 | 7691 | 0 |
| Joint retarget + deletion + affine | 48580 | 191 | 48580 | 0 |

The 1391 terminal paid gates were located in 12 banks. Banks 5,7,11 have no safe terminal target in this conservative unchanged-control/phase-argument model. 63-address fanout proposals failed on 557 or more of the 1219 legal addresses; the 127-address round also failed (best 522). This does not bound circuits with altered nonlinear controls or phase repair. No candidate KMB was generated, so official verification did not run. No main modification or submission. Vercel restart was blocked by its Hobby quota; GitHub CI replaced that runtime. The initial CI run 49041725749 failed due to an incorrect native-parser download path, repaired in cd759497.

