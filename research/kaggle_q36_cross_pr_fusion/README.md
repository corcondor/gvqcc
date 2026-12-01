# Kaggle q36 cross-PR fusion (research only)

Official comparator: #461 Kaggle q36a/q36c InvSqrt SHA c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87. q36a recorded 33.473033; q36c conditional zero-error composite 33.473742, not a confirmed live leaderboard score. Exact q36a/q36c 18-member ZIPs and native verifier were not available here. No replacement with old DQI or chemistry, no Kaggle submission or adoption.

Reviewed PRs #469–#477. Port #476 adaptive dirty-tail exchange to #469, #473 and #477 by matching the *entire suffix*, including measurement IDs, guard opcodes, rotation angle bytes and bijective physical wire map. Actual KMBs:
- #469+#476: 6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4; 35308 ops
- #473+#476: 3a7b54a3ecff8b8df8b109de31f2de0d4ac55eab68f3ff28027bdb6fad461f6e; 35319 ops
- #477+#476: fca3bfacfa2b1034d63fd56840b3d71e90b84a4ef440dd621473bf5a3250ee61; 35753 ops

All 36Q, 1751 static paid, 1690 CCX, 1597 HMR. For each full serialized candidate, local independent paired replay against original official c04bf1d0: 2 x 3,133,452 inputs; zero restore/sign/rotation-predicate differences, identical paid totals 4496502499 and 4496513168 (seeds 917889 and 211683; chunks 262144). These are not official scores or all-history proofs. The shortest fused tape is #469+#476, while #477+#476 is a chart-transport research option, not a superior score.

Novel structural affine phase-cotangent scan: each of the three 1690 CCX tapes (5070 starts total), forward defect vector, inverse affine control forms, CZ cross term, HMR debt. No admissible free-only terminal paid removal. On #477+#476 the first barriers are nonlinear 668, factor measured 574, cubic phase 202, conditional affine 212, rotation 28, quartic phase 3. Earlier HMR commute-through-target-only toggle scan also yielded 0. This is a restricted structural result, not a general lower bound.

CI reconstructs #469 and #476 directly from pinned upstream sources and replays against c04bf1d0. For local #473/#477 versions: supply the exact atlas binary with --variant and --atlas-base. All eight Lean laws are local identities/width arithmetic; not a proof of full tape. Full local scripts and receipts are separately bundled. See Amy and Ross, arXiv:2105.13410, for state/phase duality. Preserve upstream Apache-2.0 and NOTICE: Syed Asad Ali, maoxin123, Elias T.-H. Shieh and team, Mizero Lucky Gall.
