# InvSqrt36: long-range tensor quotients and high-degree invariants (2026-12-14 JST)

Research-only, not adopted. No new KMB, no official candidate validation, no paid reduction. Parent is invsqrt36_1420_5000.kmb SHA-256 be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d, 36Q, 20551 ops, expected paid 1420.5. Parent binary and original license/notice are in the preceding research commit c930779911f196d8fd197e5cd74521f21a7cc265. Original circuit author: Syed Asad Ali.

## Actual searches and exact checks
- 76 residual CCZs; 14975 cuts; 292721 sampled linear/quadratic phase functions. No one/two-term remote phase replacements in screened model.
- 8441 inputs, 160 cuts, 672 bank extensions, 13387 span checks for up to eight spaced cuts: no candidate.
- 1285 CCX targets, 172 with earlier affine source, 1249 source pairs; 555 representative single-direction gauge/phase-debt transport paths, no feasible path. 176 pair-deletion paths, none feasible. This does NOT rule out joint multi-direction nonlinear transport.
- All 1425 candidate long-distance relations (1249 affine-source and 176 product-product) verified over all 3133452 legal inputs and every formal HMR history by packed decision-DAG replay. No mismatches. 200 distinct target CCX gates. Distances >=128:1425, >=256:1418, >=512:1395, >=1024:1375, >=2048:1360, >=4096:1229, >=8192:513. Max 20083 (69→20152); maximum product-product distance 18290. Counts include duplicate representations, not independent dimensions. 241 relations / 114 target gates have degree >=8 on a 12-variable legal input subcube; 101 relations degree 12 there. Example q8(1703)*q32(1703)=q26(18508)*q32(18508), distance 16805, degree >=12.
- Suffix window [19640,19775): 4 lost data directions. 2 free linear/quadratic, 2 independent modulo free temporal phase span. 87 stable cuts [19775,20551]; 6438 distinct physical linear/quadratic features on 8439 sample inputs, rank 855. Dual certificates on 430 and 424 legal inputs separate q8 and q14 independently (pairings (1,0) and (0,1)), each annihilating every feature. Thus no purely quadratic correction in this specified temporal model. This is NOT a general paid lower bound.
- Eleven equation checks (duplicates/permutations included) verified over all 3133452 legal x and all formal HMR histories. Entry and exit data history independent; sign-phase difference zero over this unchanged parent window. Let xj=qj(19640), yj=qj(19775). Exact:
  x7 = y35 + y18(1+y20+y26)
  x9 = x7 + y20+y21+y27 + y16(y27+y34)
  x8 = y21 + (1+y16)(1+y27)(1+y34)
  y16*y27*y34 = q14(19807)*q18(19807)*q21(19807) + q1(19815)*q18(19815)*q21(19815).
  All arithmetic F2. These identities do not establish replacement-circuit equivalence.
- Exact care of q14 at cut 19640 relative to 12 coordinates [1,7,8,9,16,20,21,26,27,31,34,35]: 480 distinct care rows, no target conflicts. Evaluation ranks degree 0..6: [1,13,67,188,337,439,475]. Target absent through degree5, present degree6. 96-point parity certificate annihilates all 1586 degree<=5 monomials but pairs 1 with q14. In fixed 12-input XOR-AND and Z/CZ/CCZ/HMR sign model (no additional correlated input, no non-Clifford rotation), 3 paid active operations imply phase degree <=5, hence at least 4 paid on the activating history. Parent uses 3 CCX+1 CCZ. Not a bound on movable boundary or extra survivor wires.
- Cubic scan: 821448 evaluations and 255825 factor-pair span tests over 3 cases. q8 one-CCZ relation verified; no q14/q14+q8 solution with tested one/two cubic templates. Quartic scan incomplete (1110206 quartic terms, 9707628 tests through cut20223; no hit); separate q14 survivor-input scan 541759 cubic evals, 55449 pair tests, no hit, quartic checkpoint20154 incomplete. Do not mark these as global impossibility.
- Previous full-product relations on older parent and prior fixed-product/cubic quotient searches must not be repeated as replacement for new synthesis.

## Next exact design question
Use simultaneous multi-direction differences Delta(t)=D_t F_t, allowing changes to F_t and closure under nonlinear products. A Toffoli yields Delta_target' = Delta_target + q_a Delta_b + q_b Delta_a + Delta_a Delta_b. Mod out exact annihilator ideals of reachable states, and jointly optimize changing span, data restoration, phase debts and future observable suffix conditions. Single-direction cache paths were unsuccessful; multi-direction algorithm has NOT yet been implemented or verified.

## Artifact provenance
Full local reproducibility archive invsqrt36_longrange_tensor_audit_20261214.zip: SHA-256 fd73c85d4579fce84805ca934421264e38f99b9815db3b2d5e5e05a4593ed911. 49 members (scripts, raw JSON receipts, logs and manifest; parent binary omitted). It was generated and checked locally; the ZIP itself has NOT been transferred to GitHub in this session. This directory records summary/certificate data. No main merge or Kaggle submission.
