# Higher-order interactions in the C44 angle loaders

We enumerated joint changes at three and four distinct CCX sites on a common selection row of the R9/B127/C44 precision parent. Each edit preserves the value at both parent endpoints outside that row. Induction therefore keeps those other rows fixed after composition. We executed the full forward and reverse value tapes at the edited row. The rank-44 refit and the official resource counts refer to complete 15-bank families.

| Distinct physical sites | Site combinations | Reversible distinct angle tables | Tables with relaxed one-body floor ≤20 mHa | Nonzero highest-order finite differences |
|---:|---:|---:|---:|---:|
| 3 | 50,404 | 42,773 | 1,317 | 2,354 |
| 4 | 116,213 | 83,705 | 2,322 | 546 |

For a set of gates S, the Boolean Möbius coefficient is the XOR of the physical outputs for every subset of S, including the original circuit. A nonzero coefficient witnesses dependence beyond the sum of functions that each omit an intervention. At row 77, bank 13, the four sites at instruction offsets 4915, 4998, 5070, and 5143 have fourth-order masks 20, 114, 112, 16 and 14 across the five words. The same masks reach bank 14. Independent physical rewriting of all 16 subsets reproduced all 75 angle words in every subset. Lean proves that the selected output bit cannot be decomposed as the XOR of four responses that each omit one specified input. The witness is specific to these intervention variables and this circuit. Nineteen of the 546 quartic recipes had a one-body dictionary floor within 20 mHa. The strongest projected two-body result among those nineteen was 20.61889024 mHa.

For one-body screening, deleting dictionary column i leaves a residual in the sum of the old orthogonal complement and the normalized ith dual direction. Projecting away the new column’s component in that sum gives its exact unconstrained least-squares floor in real arithmetic. For two-body screening, the old group factors are orthogonally projected to the new rank-127 row span. The number of columns per factor remains 44. The two selected screening results were cross-checked by full QR and reconstruction of the 2926-by-2926 Gram residual. Thresholds use official two-salt measurements.

| Row | Role | Official one-body mHa | Official two-body mHa | Instructions/pass |
|---:|---|---:|---:|---:|
| 139 | Three sites, refitted W and offsets | 19.99999990 | 20.70678547 | 591,625 |
| 363 | Three sites, refitted W and offsets | 19.99999990 | 21.33342948 | 591,596 |
| 77 | Four-site Boolean witness, fixed coefficient control | 1399.36112928 | 178.79807064 | 591,671 |

We measured all three serialized candidates at 3225 paid/pass and 128 ANGLE qubits using Native KickMix 1.0.0, with 78,016 shots per salt and zero angle-word differences. Lean 4.35.0 checked all 36,570 transitions and 3,761,834 outcome/address phase coefficients per candidate. Each candidate failed the official physical acceptance test. The precision parent measured 19.99999990 and 20.54783428 mHa.

## Replay

The source family and repair code are relative to the repository checkout containing commit be6a9fd. From this experiment directory, set FIBER to the absolute path of research/c44_fiber_dag. Set OFFICIAL to the competition verifier directory containing dfthcsos and REF to its derived ref.npz (SHA-256 4ad402404140b9a8ea810992cf338975cbd689e69ef3bba1e8364913a014870f). LEAN points to the Lean 4.35.0 executable. Each output directory passed to the rebuild command must be new.

~~~bash
for row in 139 363 77; do
  python "$FIBER/joint_entry/rebuild.py" "$FIBER/artifacts/input_precision_3225.zip" \
    "artifacts/C44_mobius_row$row.zip" "rebuild$row"
  python "$FIBER/check_angles.py" "rebuild$row" --lean "$LEAN"
done
"$LEAN" evidence/QuarticWitness.lean
~~~

Each archive includes the fitted or control NPZ, all 15 KMBs, the physical recipe, phase repair terms counts, both native receipts, the independent Lean log and source notices. The rebuild command checks byte equality with every archived bank and reruns the exact interpreter. To run the native scorer, put the official verifiers and the matching KickMix 1.0.0 native module on PYTHONPATH. Run $FIBER/src/native_evaluate.py FAMILY OUTPUT [--salt SALT] with the salts in evidence/measurements.json.

The 4,404 physical singleton control and target shear recipes are archived in stable order. They were collected from the parent singleton cache enumerator and the singleton profiles of the cache and public-output candidate sets. Each physical recipe is traced against the source KMB for every composition. Run these commands in the experiment directory with fresh output paths.

~~~bash
unzip -qo "$FIBER/artifacts/input_precision_3225.zip" -d parent
unzip -qo evidence/primitive_rows.zip
export PYTHONPATH="$OFFICIAL:$FIBER/src:$FIBER/joint_entry"
export OPENBLAS_NUM_THREADS=2
for order in 1 2 3 4; do
  python src/compose.py parent "$FIBER/src" "moebius$order" "$order" 0 primitive_rows.json
done
python src/mobius.py parent/submission.npz mobius.json moebius{1,2,3,4}
for order in 3 4; do python src/rank.py parent/submission.npz "$REF" "moebius$order"; done
python src/choose_interaction.py parent/submission.npz .
python src/emit_witness.py parent/submission.npz .
python src/check_subsets.py parent row77_recipe.json row77_subsets.json
~~~

For the two refitted families, the NPZ inside each archive is the coefficient input for deterministic circuit rebuilding. Rows 139 and 363 use rank-44 factor transport plus a one-body contraction lift, a rank-43 fit with a constrained remaining direction, and local assignment-cell refinement from the preceding experiment. The source factorization for row 139’s lift is the preceding refitted row-139 pair. The source for row 363 is the precision parent. The recorded row-363 fit is an intermediate iterate. Scores in this document use the exact saved NPZ measured on both salts.
