# InvSqrt36: independent two-row CSA reconstruction on joined_merged36

This independent reconstruction reproduces the one-paid saving reported by Gemini. The original Gemini binary was not used and the replacement is not asserted to be byte-identical to it. Original InvSqrt circuit: Syed Asad Ali (NOTICE and LICENSE).

- Parent: joined_merged36.kmb at 8c5169ac58c80826f87c0cefb6f90f109a4baa69. Parent window [15873,15961) exactly matches path36.kmb at 8d8824df57fb8d9d074f1f367a46c7482a13c5d6, window [18392,18480), excluding declarations.
- Physical candidate csa5_merged36.kmb, SHA-256 f5f462889794905dc385d7c46a7f7b74b3275da1f98440b7b022dfdfd2facf1f. 36 qubits, 33 general rotations, expected paid 1425.5625 (was 1426.5625), expected HMR 1164.4375 (was 1167.4375), 19,780 operations (was 19,784), reaction depth 1,374 unchanged. Expected synthesis-inclusive cost 59,860.01846.
- Two-row window: six to five CCX, six to three HMR, 88 to 84 operations, free CZ only for measurement phase corrections. This is not Gemini's reported 71-operation implementation.
- Exact symbolic data, phase, rotation table and measurement-history equivalence: all 3,133,452 legal inputs. No later references to any of the six old internal measurement keys.
- Both salts passed with one shot for each legal input. The official 64-shot runs also both passed (200,540,928 shots per salt). Default: 59,860.05218781934; notebook: 59,860.00639897168. See [default64.json](default64.json) and [notebook64.json](notebook64.json). No Kaggle submission.

## Reproduce

Download the two pinned original KMBs under their original names in this directory. Use Python 3.12 with NumPy and KickMix. Run `python synth5.py`, `python csa5.py`, and `python certify.py`. The last command runs symbolic equivalence plus exact expected costs. `verify_submission_invsqrt.py` is the published validator used for results. `verify_memmap.py` uses the previous published Windows spawn wrapper with a memory-mapped reference cache. The cache stores the public validator's own integer return values and leaves the shot, restoration, phase, and score code unchanged. Build it with `python memref.py`; use batch 2044 for one shot and 5376 for 64 shots. Use salt notebook for the notebook run.

For the three-row experiment, `python three_row_upper.py` checks simultaneous refactorization of the three upper contributions in [15961,16077), with the six lower products kept and the left-factor span restricted to the six original upper factors. This scan found zero two-product expressions out of 651 planes on all 11,520 local words. The trace test `three_row_exact.py` and `first.cpp` treat the upper and middle outputs together with the three independent first-column products available. See the recorded scope and results in the receipts. These are interior research tests, not claimed score gains.

