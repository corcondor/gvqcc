# q36a: verified package at 33.473033 with the public 36-qubit invsqrt (2026-12-01)

Research record. Package verified with the unchanged official verifiers on Kaggle, then submitted at the owner's request
(submission ref 59195770, 2026-12-01 07:44 UTC). No merge, no change to main.

## Composition

| part | circuit | source |
|---|---|---|
| invsqrt | `c04bf1d09ff7e51b`, 36 qubits | public: maoxin123's `c52e0b94` with the deferred phase repair of Elias T.-H. Shieh and team (mizeroluckygall's notebook v17); rebuilt byte for byte with `research/r3262_maoxin36/build_deferred.py` (#453/#454) |
| dqi | `4b5721411adc239f`, 900 qubits | public circuit (Tony Li, on Team ThemBones' decoder and Atakan Aldemir's carry decoder), unchanged |
| chemistry | r3262 loaders (3,262.0 Toffolis per pass) with the refitted npz `c8fd4ae86372fc94` | this team, on the public lineage |

Upstream Apache-2.0; original builder **Syed Asad Ali**, then the contributors above and in the NOTICE files of the kit.

## Official verification (see `verification_q36a.log`)

| task | salts | result | cost |
|---|---|---|---|
| invsqrt | default, notebook-verification | PASS, 200,540,928 shots each, worst error/tolerance 0.99882 | 60,159.251 / 60,159.256 |
| chemistry | default, notebook-verification | PASS, 78,016 shots | 247,459,615.333 (both) |
| dqi | default | PASS, 0 value / 0 phase errors | 305,041,647,011.4 |

Combined score 33.473033 (same value from the reference-cost formula and from the certified public package).
submission.zip sha256 `d230a53a0135fed5bd2c70d470adb972f8c69ce7f82f349bc0357b8c5bf3d1a7`.
The npz has the same member names, npy format, shapes and dtypes as the one already scored, as the metric requires.

## Why the public DQI and not 24e9d894

* `dqi_weight35_check.log`: on one weight-35 input, the unchanged official kickmix gets a **value error with 24e9d894**
  under all three HMR seeds, while `4b572141` is correct. 24e9d894 is therefore not behaviour-preserving; its anchor
  rewrites should be checked against the parent with paired inputs before adoption. The known failing inputs of
  `4b572141` (8) pass on 24e9d894, so the failure sets differ; the rates are being compared on common inputs.
* r3262 (DQI 24e9d894) scored 33.29261 publicly: one failing shot below its 33.343589. The same file meets the same
  public draw, so a package with 24e9d894 would lose that shot again (about 33.422 instead of 33.4735).

## PR #392 (d613bbab) on a 31 GiB host, reaction_depth omitted

Unchanged verifier except the unscored `reaction_depth` field: PASS at both salts, 0 errors, costs 305,023,820,821.93 and
305,026,683,687.82. Peak 16.2 GiB without that field. It still cannot finish the full official verify (reaction_depth)
on a 31 GiB host.

## Further invsqrt savings on c04bf1d0 (own checker, all 3,133,452 inputs)

* Rotation angles are already optimal for the full domain (exact LP: margin 58,803,256 -> 58,803,289 units).
* No exact local saving: no Toffoli with a missing control combination or an affine output; only two never-executed ops.
* Deleting any of the 497 conditional blocks cannot be repaid with Z/CZ at one or many later points (linear and
  quadratic features, masked by the block's condition).
* Single substitutions with multi-point repayment (3,063 data-clean candidates): in progress.

## Files

`build_kernels.py` (builds and verifies the package in private kernels; replace OWNER with your account),
`dqi_weight35_check.py` (the paired check above), the two logs.
