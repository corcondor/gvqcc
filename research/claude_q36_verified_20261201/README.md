# Verified 33.4730 / 33.4737 packages with the public 36-qubit invsqrt, and why the DQI draws fail (2026-12-01)

Research record. Packages verified with the unchanged official verifiers on Kaggle and submitted at the owner's request.
No merge, no change to main.

## Packages

Both use chemistry = r3262 loaders (3,262.0 Toffolis per pass) with the refitted npz `c8fd4ae86372fc94`
(247,459,615.333), and invsqrt = `c04bf1d09ff7e51b`, 36 qubits (maoxin123's `c52e0b94` with the deferred phase repair
of Elias T.-H. Shieh and team; rebuilt byte for byte with `research/r3262_maoxin36/build_deferred.py`, #453/#454;
official PASS at two salts, 200,540,928 shots each, 60,159.251 / 60,159.256, worst error/tolerance 0.99882).

| package | dqi | official dqi runs | zip sha256 | combined | submission |
|---|---|---|---|---|---|
| q36a | public `4b5721411adc239f` (900Q) | PASS, 0 errors (default); notebook-verification had 1 value error in earlier certification | `d230a53a...` | 33.473033 | ref 59195770 |
| q36c | public `3fb3bafb43fe78f5` (konrad, team The Loose Goose) | PASS with 1 value error (default) and 2 (notebook-verification) | `4e52c443...` | 33.473742 with 0 failures | ref 59196416 |

Public scores were pending when this was written.  Original builder **Syed Asad Ali** (Apache-2.0); see the NOTICE files
in the kits for all contributors.

Which to keep as final selections: the two have different DQI bytes, so their private draws are independent.
`3fb3bafb` is cheaper and its public draw had no failure (inferred from two published public scores), but it fails
all 8 known failing inputs of `4b572141` and failed 3 shots over two local salts (4b572141: 1).

## Why 24e9d894 was not used

* `dqi_weight35_check.log`: on one weight-35 input the official kickmix gets a value error with 24e9d894 under three
  HMR seeds, while 4b572141 is correct.
* r3262 (DQI 24e9d894) scored 33.29261 publicly, one failing shot below 33.343589; the same file meets the same public
  draw, so a package with it would lose that shot again.

## What makes the DQI fail (analysis of 4b572141 and 24e9d894)

* On 4b572141 every observed typical-weight failure (8 of 8, plus a new one found by random scan) is the same event: an
  element x of GF(2^24) that the stage-Q1 decoder inverts (through its norm to GF(2^12) and GF(64)) is exactly 0.  The
  inverse silently returns 0 and the syndrome register comes out scrambled.  Failing inversion blocks (counting Q1's
  89 GF(64)-core blocks from 0): 7, 10, 43, 45, 51, 60, 61, 82.  Never zero in 5,700-10,974 passing inputs of the same
  weight.  The weight <= 17 cutoff inputs show the same signature.
* The structural estimate (about 85 must-be-nonzero blocks x 2^-24 = 5.1e-6 per shot) matches the measured 4.9e-6.
* 24e9d894 computes different inversion values (none of 4b572141's), passes those 8 inputs and fails others with the
  same signature (4 in 487,424 random inputs, 95% range about 2e-6 to 2e-5).  The anchor rewrites are therefore not
  value preserving.
* Which inputs fail is decidable by simulation; which shots the secret salt draws is not.  A rough repair estimate
  (zero test per block) is several hundred to 2,000 Toffolis against a break-even of about 700.

## PR #392 (d613bbab) on a 31 GiB host, reaction_depth omitted

PASS at both salts, 0 errors, costs 305,023,820,821.93 and 305,026,683,687.82; peak 16.2 GiB without that field.  It
still cannot finish the full official verify on a 31 GiB host.

## Further savings on c04bf1d0 (own checker over all 3,133,452 inputs)

* Rotation angles are already optimal (exact LP: margin 58,803,256 -> 58,803,289 units).
* No exact local saving: no Toffoli with a missing control combination or an affine output (`savings.cpp`).
* Deleting any of the 497 conditional blocks cannot be repaid with Z/CZ at one or many later points.
* All 3,063 data-clean single substitutions (`subsearch.cpp`), multi-point repayment with linear and quadratic features
  masked by the condition (`repay3.cpp`): none repayable.  These searches are limited to those feature classes.

## Lean

`research/r3262_mizero36/DeferredPhase.lean` (#453) checked locally with Lean 4.35.0: 5 theorems, no axioms.  It proves
the repayment law, not the whole circuit; the circuit identity is established by the exhaustive and official runs.
