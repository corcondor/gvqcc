# Factor-free Frobenius phase contraction — RESEARCH, NOT ADOPTED

Follow-up to the norm-residue research. Original field and GVQCC lineage: Syed Asad Ali, Apache-2.0; preserve upstream LICENSE/NOTICE. No submission or merge.

For reciprocal locator F(T), weighted numerator V(T), Q=1/F and b=2^h, V/F=V F^(b-1) Q^b. With W=V F^(b-1), the desired phase is Tr(sum_j W_j sum_i f_(j+bi) q_i^b). The public coefficient transform is linear in q_i^b. W is evaluated on fixed interpolation points rather than explicitly expanded. The reciprocal uses characteristic-two doubling and restricted middle convolutions.

The exact CPU algorithm starts from raw S1..S70, computes the reciprocal locator via BM and never enumerates support/amplitudes in the decoder. 288 common inputs including 136 forced first-moment cancellations, zero errors. Old tower/CRT phase-stage mean observed nontrivial multiplication 4586.8403 and inversion 95.0486. New b=8 mean scheduled variable-product slots 1241.0278. Dense weights 30..35: old 10318.7917 versus new b=4 scheduled slots 1808.3333. The counters have different scope; not paid or a physical circuit cost claim. Fixed padded degree35 b=8: 2006 slots including 70 for numerator, 816 reciprocal, 1120 evaluation. Raw-to-padding physical ABI not implemented. No phase-stage inversion for normalized F, although BM and nonmonic physical-seam normalization require inversion.

## Real archived D,N seam audit

Archived 86c20e03 snapshots from GVQCC_889Q_f8108a0e_rebuild_and_tests(1).zip; capture SHA256 f0d0d8b01f64ffca63648d1e32e90b6df3aecd996ab30305c138cd9579e506c9. 256 real previously measured states, two random public masks each. The actual degree68 gauge polynomial U has no zeros on GF4096*. Consequently f(x)=t(x)/(x U(x)) spans arbitrary public masks and no projection on a zero locus is needed. Normalize D,N by the common nonzero leading coefficient of D. Apply the new formula directly to the rational boundary, including repeated padding factors. Results: 488/488 regular phase matches (192 ordinary, 128 delayed weight29..35, 104 balanced, 64 fixed7443). Twelve collapsed D=N=0 captures; a zero/projection-only replacement errs on 12/24 masks. These are CPU calculations on archived physical captures, NOT new Native runs.

Existing archived collision: 88,855,106 (zero-based) HMR q866 -> b52391 erases the distinction between weight1 and weight15 inputs. In 256 previously measured lanes the quantum and classical states coincide after the operation. The raw-to-rational extraction must be repaired before a complete general physical splice can succeed.

## Limits
For fixed degree35 and b=8 the current CPU schedule materializes 512 reciprocal words, 511 variable, i.e. 6132 extra data bits before scratch. It cannot be directly allocated in the 889Q layout. This is an implementation-specific space requirement, not a circuit lower bound. Need a reversible streaming/transposed contraction and preservation of raw syndrome information at extraction. No new complete KMB, Lean execution, Native KickMix, official salt evaluation or score gain. Do not add the CPU slot differences to the previous paid measurements.

Reproduce CPU: node phase_cpu.js > receipt.json.
