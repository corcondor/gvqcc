# 36Q InvSqrt: causal fusion of measurement-controlled phase pulses

Baseline: Syed Asad Ali-derived [small.kmb](https://github.com/corcondor/gvqcc/blob/2a1ba12bdf060ac8a9161c2e16be03614f153b67/research/invsqrt36-local-equations-20261212/small.kmb), SHA-256 `117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613`. See the source directory's NOTICE and LICENSE.txt. This follow-up records negative results and a cost-neutral executable control. No submission.

## Screening real candidates

- There are 19 CCZ locations. For each, form the sign exponent for the executed branch. In a window of the next 275 operations use the original cut and up to 10 permitted later cuts, prioritizing cuts immediately after a non-affine operation. Only later cuts outside a classical condition stack are allowed. A guard can be retained as a classical flag, so no new qubits are needed.
- Domain panel: all x=1..19,000 plus 5,000 pseudorandom x; deterministic fair-bit draws provide one measurement history per row. Across 134 cut selections no individual CCZ could be replaced by a sum of available quadratic columns on this panel. In particular, a held-out full-domain replay rejects sample-only late replacements with counterexamples starting at x=1029 and x=8193. This is not a full search over arbitrary cuts, alternate intermediate operands, or arbitrary classical partitions.
- Consider 42 existing pairs (i,j), i<j<=i+512. Reduce the difference of their quantum predicates modulo the available free quadratic columns for the original guard of i. A nonzero residual on these rows disproves equality for that exact dictionary. Only 8252→8255 passed and it needed no free correction. Its two original guards are disjoint. Also tested same-cut affine replacements for all 1,639 CCX and 54 CSWAP; none satisfied the initial panel for the stated target-excluding template.

## Actual circuit check, not a projected saving

The zero-based text indices count the 23 register declaration lines. At 8252 and 8255, both CCZ act on q13,q15,q1 without changing the intervening quantum basis state. Write p=b522 and m=b519 at the first gate. The two original guards are p and (1+p)m. Their fusion guard is p XOR m XOR pm, implemented using only existing classical control and one new classical bit. The HMR coins determining p are independent of the fresh m; the average paid for the pair is 3/4 before and after. No non-Clifford angle was changed, and the local truth table covers every value. The guard's construction is deliberately generic, not an input-dependent oracle.

Both parent and fused control ran the public verifier across all 3,133,452 legal inputs, one shot per x, with the same explicit seed=10173 and batch size 2044. Both passed at 36Q, 33 rotations, mean paid 1431.0032054105186, mean T 5.497817423084828, and cost 60055.86420773779. Read the two raw receipts directly. These are common-seed regression tests, not independent two-salt 64-shot reruns. The 64-shot competitive baseline stays unchanged; the new tape is not adopted.

## Next useful change

Changing only the selector cannot yield a gain on the disjoint pair. Instead create a new intermediate-product candidate jointly for two arithmetic rows; require both arithmetic outputs and phase debts on reachable rows, and charge the live range/restoration cost before synthesis. The existing fixed-arithmetic screen does not rule this out.

## Reproduce

Set PYTHONPATH so KickMix 1.0.0 is available. Obtain the baseline and public verifier from the links below; run in this directory.

```sh
base=https://raw.githubusercontent.com/corcondor/gvqcc/2a1ba12bdf060ac8a9161c2e16be03614f153b67/research/invsqrt36-local-equations-20261212
curl -fsSL "$base/small.kmb" -o small.kmb
curl -fsSL "$base/reproduce/verify_submission_invsqrt.py" -o verify.py
python -c 'import kickmix as km; print(km.Circuit.from_file("small.kmb"),end="")' > small.ops
python screen.py
python check.py
python affine.py
python future.py
python span.py
python pairspan.py
python fuse.py
python verify.py small.kmb --seed 10173 --shots-per-x 1 --batch-size 2044 --max-workers 4
python verify.py fused_guard.kmb --seed 10173 --shots-per-x 1 --batch-size 2044 --max-workers 4
```
