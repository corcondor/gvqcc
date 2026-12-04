# One address shear on the C44 precision parent

Fixed input NPZ SHA-256 is `9c40b7f01224fcc33550e311432eef8dbd474a8e4b929b7fdc269450ebedad3c`. For every nonzero 11-bit displacement d, enumerate every mask m and bit b with even inner parity of d and m. The address update is x XOR d when parity(m AND x) XOR b is one. Retain maps preserving the valid domain and one-body address set. One script enumerates the kernel of the forbidden address equations. Another independently tests all the Boolean truth tables.

The 7,232 group-changing parameter triples yield 2,153 different lists of exchanged pairs and 2,148 different group memberships. Including the group-preserving cases gives 9,728 parameter triples. The strongest combined numerical lower bounds on two-body error for the 2,148 changed memberships range from 20.10906935 to 51.06868457 mHa. The full-domain enumeration imposes no limit on the number of swapped pairs. The screening fixes the original 1,143 orbitals and allows arbitrary real symmetric coefficients within each new group. The computation uses float64 QR and Gram calculations. The rational weak-duality lemma was checked in Lean 4.35.0.

Read the files in this order. `all_bounds_summary.json` reports the final counts. `all_11bit_shears.json` stores the exact patterns; the partner of each left address is its XOR with d. `partition_bounds.json` gives the float64 lower bounds for all cases. `affine_certificate.json` adds all-atom residual witnesses for the five inconclusive cases, drawn from the earlier 85 patterns. Two of those 85 represent the same group partition.

Set PYTHONPATH to the project directory containing donor_screen.py and the unmodified official_verifiers directory. PARENT denotes the precision NPZ, REFERENCE the symmetric packed FeMoCo reference containing F. Run from this folder. Set EVIDENCE=../evidence. The original receipts are available there. The following commands regenerate them in the working directory. Copy ../evidence/affine_partitions.json to restricted_screen.json and ../evidence/affine_certificate.json to affine_certificate.json before running them.

    python all_shears.py all_11bit_shears.json
    python audit_shears.py all_11bit_shears.json all_shears_audit.json
    python partition_dual.py "$PARENT" "$REFERENCE" all_11bit_shears.json partition_bounds.json
    python joint_dual_screen.py "$PARENT" "$REFERENCE" restricted_screen.json joint_dual_screen.json
    python dual_sweep.py "$PARENT" "$REFERENCE" restricted_screen.json joint_dual_screen.json dual_sweep.json
    python collect_restricted.py .
    python merge_shear_bounds.py all_11bit_shears.json partition_bounds.json restricted_rebuilt.json all_bounds_summary.json unresolved.json
    lean -DwarningAsError=true DualResidual.lean
    lean -DwarningAsError=true AddressTransport.lean

`../README.md` derives the dual certificate. `conjugate.py` emits all 15 KMB files from an approved word-permuted NPZ and a parent family, using the repository modules native_kmb and verify_native_extended.

The two-shear comparison uses 85 first-stage representatives in each position, with or without one fixed internal shear. Reproduction commands follow.

    python compose_shears.py ../../evidence/affine_partitions.json ../../evidence/all_11bit_shears.json composite_patterns.json
    python composite_dual.py "$PARENT" "$REFERENCE" composite_patterns.json composite_bounds.json
