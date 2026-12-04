# Reproduce the precision-parent cache intervention

The seven-bit C44/B127/R9 parent is the 15-bank family with NPZ SHA-256 `9c40b7f01224fcc33550e311432eef8dbd474a8e4b929b7fdc269450ebedad3c`. The input archive is `input_precision_3225.zip` from the preceding group-local synthesis experiment. It includes third-party attribution and reference hashes.

## Inputs

Use Python with NumPy and SciPy. Set the paths below to the new research scripts, the previous experiment's `src` directory containing `verify_native_extended.py`, `native_kmb.py`, `native_evaluate.py`, and the unchanged official verification package containing `dfthcsos`. The physical model needs the official FeMoCo FCIDUMP and fixed shifts. The residual reference `ref.npz` contains the 2,926 by 2,926 packed two-body matrix `F`; its SHA-256 is `4ad402404140b9a8ea810992cf338975cbd689e69ef3bba1e8364913a014870f`. Native validation uses KickMix 1.0.0, and the complete binary checker uses Lean 4.35.0.

```bash
export METHODS=/path/to/this/research/src
export PREVIOUS=/path/to/preceding/research
export OFFICIAL=/path/to/official_verifiers
export REFERENCE=/path/to/ref.npz
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$OFFICIAL:$PREVIOUS/src"
mkdir -p parent evidence
unzip -oq "$PREVIOUS/artifacts/input_precision_3225.zip" -d parent
sha256sum parent/submission.npz "$REFERENCE"
banks=(14 13 12 11 10 9 8 7 6 5 4 3 2 1 0)
```

## Generate the two-body and one-body coordinate tables

`cache_search.py` and `sparse_gf2.py` solve each off-group constraint over GF(2) using both word endpoints. For an original scratch product with controls p and q, trial rewrites change one control or shear both controls and simultaneously solve for an affine target correction. A product that feeds other paid ANDs can change several output lanes differently for different addresses. The scratch search covers all 15 banks. The archived run used all masks with weight at most eight returned by its basis enumeration. The candidate set is restricted to the scanned generator families.

`cache_trajectories.py` traces all forward and reverse transitions on every possibly changed row. It filters on selection/scratch and declared angle behavior. It also records the initial measurement-phase failures. An angle table in this intermediate file is not yet a phase-correct circuit.

```bash
python "$METHODS/cache_search.py" parent "$PREVIOUS/src" evidence/cache.json "${banks[@]}" --paired
python "$METHODS/cache_trajectories.py" --family parent --base "$PREVIOUS/src" \
  --screen evidence/cache.json --output evidence/body
python "$METHODS/cache_search.py" parent "$PREVIOUS/src" evidence/head.json "${banks[@]}" --paired --head
python "$METHODS/cache_trajectories.py" --family parent --base "$PREVIOUS/src" \
  --screen evidence/head.json --output evidence/head
```

These commands yield 10,789 two-body and 2,951 one-body nonzero value maps. All initially have measurement-phase debt. Only the specific families whose binary and native receipts are included were fully repaired and evaluated.

## Compare with the former output-only space and generate coupled pairs

```bash
python "$METHODS/cache_search.py" parent "$PREVIOUS/src" evidence/old_free.json "${banks[@]}" --output-gates
python "$METHODS/cache_search.py" parent "$PREVIOUS/src" evidence/old_pair.json "${banks[@]}" --output-gates --paired
for name in old_free old_pair; do
  python "$METHODS/cache_trajectories.py" --family parent --base "$PREVIOUS/src" \
    --screen "evidence/$name.json" --output "evidence/$name"
done
python "$METHODS/compare_spaces.py" parent evidence/body/feasible.json evidence/membership.json \
  evidence/old_free/feasible.json evidence/old_pair/feasible.json
python "$METHODS/joint_cache_output.py" evidence/body/feasible.json evidence/pairs.json \
  evidence/old_free/feasible.json evidence/old_pair/feasible.json --max 3
python "$METHODS/cache_trajectories.py" --family parent --base "$PREVIOUS/src" \
  --screen evidence/pairs.json --output evidence/coupled
python "$METHODS/rank_pairs.py" --family parent --reference "$REFERENCE" --physics "$OFFICIAL" \
  --candidates evidence/coupled/feasible.json --singles evidence/body/feasible.json \
  evidence/old_free/feasible.json evidence/old_pair/feasible.json --out evidence/coupled_rank
```

`compare_spaces.py` imports certificate reduction from `finite_cofactor.py`. It compares exact packed physical angle differences, independently per group. The output-only span has rank 1,182. Adding the cache maps gives rank 10,162. All 10,789 individual changes lie outside the former span. In the two-site experiment 52,233 physical site pairs yielded 42,128 distinct reversible values. Exactly 4,646 have a nonzero mixed finite difference beyond the XOR of their two individual changes. The combined search contains both two-scratch and scratch-plus-output pairs. ID 5870 is a pair of scratch gates. ID 3677 is a scratch gate plus an output gate.

`rank_pairs.py` updates the full Hamiltonian Gram residual for the finalists. For screening it bounds the omitted quadratic contraction using the exact Frobenius norm of the incumbent residual. It ranks fixed-coefficient candidates. Coefficient-refitted official measurements are recorded separately.

## Rebuild the selected KMBs

`repair_cache.py` consumes the exact selected gate recipe, recomputes every measurement debt on both reachable endpoints, assigns distinct classical indices to HMR outcomes, and expresses each debt as Z/CZ corrections on wires available strictly after that HMR. Its final verification reads the emitted KMBs. If a debt cannot be represented it leaves a failure report instead of certifying the partial family.

```bash
python "$METHODS/repair_cache.py" --family parent --verifier "$PREVIOUS/src" --physics "$OFFICIAL" \
  --candidates evidence/body/feasible.json --id 384 --out family384 --coefficients /path/to/selected/body384/submission.npz
python "$METHODS/repair_cache.py" --family parent --verifier "$PREVIOUS/src" --physics "$OFFICIAL" \
  --candidates evidence/head/feasible.json --id 55 --out family55 --coefficients /path/to/selected/head55/submission.npz
python "$METHODS/repair_cache.py" --family parent --verifier "$PREVIOUS/src" --physics "$OFFICIAL" \
  --candidates evidence/coupled_rank/short.json --id 5870 --out family5870
```

For a selected fitted family the NPZ may be taken from the released output archive. This rebuilds all KMB bytes independently of the saved KMBs. Omitting `--coefficients` produces the original-factor warm candidate. For a single patch or multiple patches, a one-element JSON list containing the saved `recipe.json` is also accepted, which enables direct rebuilding without repeating the search. A mismatch between the fitted angular table and the selected recipe raises an error.

```bash
python "$PREVIOUS/check_angles.py" family384 --lean /path/to/lean-4.35.0/bin/lean
python "$PREVIOUS/src/native_evaluate.py" family384 family384/native_default.json
python "$PREVIOUS/src/native_evaluate.py" family384 family384/native_fresh.json --salt c44-body-2
```

For the two-site family use salt `c44-mixed-2`, and for the one-body families use `c44-cache-joint-2`. Each native evaluation uses 64 shots over 1,219 selection addresses. Each reported direct binary check covers 36,570 transitions and 3,761,834 HMR phase/address coefficients. Physical feasibility still requires both Hamiltonian residuals to be at most 20 mHa.

## Complete singleton support inside the scanned affine-control families

The earlier candidate set enumerated a basis when the group kernel dimension exceeded six. The second pass asks for each of the 127 individual group addresses by exact membership, using both endpoints simultaneously. It uses the same gate/control families, and therefore makes no general optimality claim for all reversible circuits. It produced 4,080 singleton tables, including 3,746 different from the earlier 10,789 tables. A combination of basis coefficients inside a single physical gate still costs one original CCX.

```bash
python "$METHODS/cache_search.py" parent "$PREVIOUS/src" evidence/units.json "${banks[@]}" --paired --singletons
python "$METHODS/cache_trajectories.py" --family parent --base "$PREVIOUS/src" \
  --screen evidence/units.json --output evidence/units
python "$METHODS/repair_cache.py" --family parent --verifier "$PREVIOUS/src" --physics "$OFFICIAL" \
  --candidates evidence/units/feasible.json --id 132 --out family132 --coefficients /path/to/selected/body132/submission.npz
python "$METHODS/joint_cache_output.py" evidence/units/feasible.json evidence/unit_pairs.json \
  evidence/old_free/feasible.json evidence/old_pair/feasible.json --max 1
python "$METHODS/cache_trajectories.py" --family parent --base "$PREVIOUS/src" \
  --screen evidence/unit_pairs.json --output evidence/unit_pairs
python "$METHODS/rank_pairs.py" --family parent --reference "$REFERENCE" --physics "$OFFICIAL" \
  --candidates evidence/unit_pairs/feasible.json --singles evidence/units/feasible.json \
  evidence/old_free/feasible.json evidence/old_pair/feasible.json --out evidence/unit_pairs_rank
python "$METHODS/repair_cache.py" --family parent --verifier "$PREVIOUS/src" --physics "$OFFICIAL" \
  --candidates evidence/unit_pairs_rank/short.json --id 675 --out family675
```

ID 132 changes row 665 in the last bank. Its five final angular words change at one scratch site, position 4831. The original independent HMR outcome 4 has a two-endpoint defect. The compiled certificate pays this debt with 1,259 affine/quadratic phase terms, without an additional paid gate. The singleton-pair pass examined 16,667 physical pairs and produced 15,798 distinct angle maps. Exactly 3,942 exhibited a nonzero mixed finite difference. The best fixed-W result from that pass, ID 675, acts at positions 4985 and 5058 in bank 14 on row 139. Independent search passes can overlap and their candidate counts should not be summed without deduplication.

## Local support and the mixed term

For an old product `p q`, control changes `A, B`, and an affine correction `E`, the difference on the scratch wire is

```text
H = p B XOR q A XOR A B XOR E .
```

All inputs on both endpoint tapes outside the chosen group are constrained to have `H=0`. When a later AND reads the changed scratch wire, its output response depends on its other operand at that particular address. Therefore a local change at the cache can alter a different collection of output bits at different addresses. For two distinct sites, the actual combined change must be traced, because one site may feed the other. At row 139 in bank 14, the five final words for pair 675 are:

| Configuration | Final five words |
| --- | --- |
| Parent | 60, 124, 99, 94, 95 |
| Only first site | 94, 122, 127, 50, 77 |
| Only second site | 80, 108, 29, 48, 81 |
| Both sites | 56, 12, 109, 60, 37 |
| XOR of all four rows | 10, 102, 108, 96, 102 |

The final row is the mixed finite difference. It remains nonzero in all five word lanes and cannot be produced by adding those two isolated changes. The full 15-bank KMB for this pair was separately phase-corrected. The retained affine/quadratic phase witnesses establish existence on the reachable states; the number of free gates in these witnesses has not been minimized.

The final row-665 refit has NPZ SHA-256 `bd60f62c9ab3f6da91d4ffbb28a1bab3fd68443cacee8ae689138fb4a922e4bc`. Native KickMix 1.0.0 evaluated 78,016 shots on each of two salts, with zero angle differences, 3,225 paid/pass, E1 = 19.9999998999990 mHa, E2 = 20.6921620696779 mHa. Direct Lean 4.35.0 checked the serialized family with 589,013 instructions per pass. Use `attach_coefficients.py EXISTING_FAMILY FITTED_NPZ OUTPUT --verifier "$PREVIOUS/src"` to attach the identical-angle NPZ without regenerating measurement corrections; the helper checks the tree and angular table and reruns the full serialized KMB verifier. No submission is part of these commands.

The selected row-139 pair 675 refit is `final_675_backup`, with NPZ SHA-256 `e740dff423b267d5746d7e11fea11bbf3838f2f173a67acbc1db668a696cd4f5`. Native KickMix measured E1 = 19.6596691615346 mHa and E2 = 20.6235364130161 mHa for salts `default` and `c44-conditioned-2`, each with 78,016 shots and zero word differences. Direct Lean 4.35.0 passed 36,570 transitions, 3,761,834 HMR/address coefficients and 590,273 instructions per pass, with 3,225 paid gates. A tighter refit predicted E2 = 20.58821103 mHa but the official verifier measured E1 = 20.39802666 mHa. The selected NPZ passes the one-body condition. Two-body threshold remains 20 mHa.
