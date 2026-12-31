# DQI: the official verifier's memory limits circuit size (2026-12-01)

Research record only. No submission, no merge, no change to main.

## 1. Memory of the official DQI verifier (measured)

`verifiers/dqi/verify_submission_dqi.py` `verify()` builds its report with `circuit.reaction_depth()` after all shots
have been simulated. On a Kaggle CPU kernel (MemTotal 31.3 GiB), with the unchanged kickmix:

| circuit (file sha256 prefix) | instructions | after load | peak in `reaction_depth()` | result |
|---|---|---|---|---|
| 24e9d894b98af548 | 158,899,695 | 1.32 GiB | 17.32 GiB | depth 44674 |
| d613bbab62a91a80 (PR #392, packaged) | 495,793,857 | 4.07 GiB | killed (SIGKILL), highest sample 29.55 GiB | none |

The unchanged official verification of d613bbab, run without a time limit, passed the fixed replays and was then
killed about 29 minutes into the default-salt run. A 16-batch run showed that simulation itself completes; memory
grows afterwards.

Inference (not verified in kickmix source): the 24e9d894 peak equals load + 16.00 GiB exactly, which fits one
power-of-two buffer of 64 bytes per instruction. If so, any circuit above 2^28 = 268,435,456 instructions needs at
least 32 GiB on top of the loaded circuit and cannot be scored on a 31.3 GiB machine. That covers #392, #428, #441
and #443 (about 496 to 499 million instructions). The scoring host's memory is not documented.

Reproduce: `measure_reaction_depth.py KICKMIX_DIR a.kmb b.kmb`.

## 2. A verified full package (not submitted)

| task | identity | official verifier (unchanged) on Kaggle |
|---|---|---|
| invsqrt | circuit cd60b936c9354d85 | PASS, cost 60,865.133 |
| chemistry, 3262.0 Toffolis per pass | submission_sha256 d7d11b7d4fecb8b6 | PASS, cost 247,459,615.706 |
| DQI | circuit 24e9d894b98af548 | PASS on salts "" and "notebook-verification", 0 errors, costs 305,029,000,779.70 and 305,030,010,629.80; fixed replays pass |

Combined score by the competition formula: 33.343589.

## 3. DQI failing shots outweigh small paid savings

From the official `repetition_overhead` / Clopper-Pearson code at 102,400 shots, with everything else fixed:
one failing shot costs 0.0509 score points and two cost 0.0940. Paired on identical inputs (three fixed batches,
three seeds each), d613bbab executes 5.66 Toffolis fewer than 24e9d894, worth about 0.0002.

## 4. Ledger of small improvements, PRs #281 to #446 (our reading; mostly not re-run)

- Chemistry and invsqrt: no paid saving beyond 3262.0 Toffolis per pass and expected 1404.625.
- DQI: the Gray128 / #392 line is about 5.7 to 6 executed Toffolis below 24e9d894; v5 to v6.3 add about 0.6 more.
  All of these are above the instruction count in section 1, and v5 onwards cannot be rebuilt from the public files.
- Donor integration (#436, #438, #444): the connector has to hand the donor a factored locator. Known ways of
  getting it cost far more than the roughly 9.7k-Toffoli budget (estimate).
- A route under the limit: more exact anchors on 24e9d894, about +11.9M instructions each; 16 anchors would save
  about 3.8 executed Toffolis (screen estimate only, not built).
