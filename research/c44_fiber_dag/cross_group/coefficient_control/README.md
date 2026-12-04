# Frozen-angle coefficient control and equivalent address permutation

We held all 1,219 × 75 words of the C44/B127/R9 precision parent fixed. We refined the nine sets of rank-44 coefficients and offsets at an active eigenvector assignment boundary, then rotated each group’s 44 coefficient columns and offsets together to reduce its L1 normalization. The active-set run used a one-body target of 19.99999999 mHa, assignment margin 1e-8 and 220 iterations. Its parent used a one-body target of 19.99999990 mHa. The two-body change is very small.

| Official Chemistry result | Original precision parent | Frozen-angle refit | Equivalent CNOT permutation |
|---|---:|---:|---:|
| One-body error, mHa | 19.9999999000 | 19.9999999900 | 19.9999999900 |
| Two-body error, mHa | 20.54783427669401 | 20.54783423572792 | 20.54783423572792 |
| Effective normalization | 49.29965913 | 49.16468365 | 49.16468365 |
| Paid/pass | 3225 | 3225 | 3225 |
| ANGLE qubits | 128 | 128 | 128 |

The coefficient control lowered the two-body measurement by 0.00000004096609 mHa and the effective normalization by 0.13497548. Both new families failed the 20 mHa two-body threshold. All four native runs used KickMix 1.0.0 and 78,016 shots, with zero word differences. Both rebuilt families passed direct Lean 4.35.0 checks of 36,570 transitions and 3,761,834 measurement/address coefficients each.

The control for physical equivalence conjugates each of the 15 banks by CNOT from address bit 4 to bit 0 on entry and exit. The involution sends address a to a XOR ((a >> 4) AND 1). It permutes 32 one-body rows within the head and 576 two-body rows within their existing groups. The corresponding W and U rows follow the same permutation. This operation changes 3,004 words in bank 0 across all legal addresses. The two measured physical metrics agree to floating-point precision. The unchanged angle dictionaries, up to within-group row order, isolate the effect of the coefficient refit.

## Rebuild and measure

The single coefficient NPZ contains the frozen-angle fit. The precision parent supplies the 15 source binaries. Rebuilding regenerates all 30 KMBs and both NPZs and compares their SHA-256 values to the measured files. The original family has 587,674 instructions/pass and the permuted family has 587,704. The binaries and coefficient file are verified before the reports are emitted. Let FIBER be the absolute path of research/c44_fiber_dag and let LEAN be the Lean 4.35.0 executable.

~~~bash
export PYTHONPATH="$FIBER/src:$OFFICIAL:$KICKMIX"
python rebuild_control.py "$FIBER/artifacts/input_precision_3225.zip" coefficients.npz recheck manifest.json
"$LEAN" WithinGroup.lean
for variant in original permuted; do
  python "$FIBER/check_angles.py" "recheck/$variant" --lean "$LEAN"
  python "$FIBER/src/native_evaluate.py" "recheck/$variant" "$variant-default.json"
  python "$FIBER/src/native_evaluate.py" "recheck/$variant" "$variant-fresh.json" --salt c44-matched-coeff-2
done
~~~

For the numerical fit, bounded_margin_release.run in the preceding joint_entry directory takes the parent model and seed, a 19.99999999 mHa cap, 220 iterations and margin=1e-8. Its Model uses the pinned packed FeMoCo reference. Pass the resulting submission.npz to joint_entry/smooth_gauge.py for the orthogonal-column rotation. The final solver and rotation histories are included.
