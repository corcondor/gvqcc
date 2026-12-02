# Three-root destructive measurement loan on #619 (research only)

Pin exact 900Q #619 KMB 2fdbafa57f9527c9d6b2275615f56953c8b21d2e2530819d0f402aa6a122dfdd; the latest #620 is a negative result on the #618 v2 continuant and is not a better complete paid baseline. Actual replacement [123360001,123360216) -> 221 instructions. Child a2233e4acb13ea80c9f7a74faa5e55ce70bd1ac0d9a4513fc0a624d95a9b5d79. No other packed instruction-stream bytes altered. All old externally referenced W measurement bits preserved; private bits audited outside replacement.

Two protected roots are the lending guards; third root is a residual-product input, not a lender. Groups of 5,5,3 literals, 11 residual inputs, four clean scratch wires and ten borrowed W coordinates. Preserve the third root until reverse cleanup; HMR it only after the borrowed targets have been repaid. Exact ANF proof over 24 arbitrary W coordinates, all four root-coin branches and all other symbolic private coins; 24 output coins retain identities. BDD expectation conditional paid 31.5 ->31, CCX 28.5->28, HMR 37.5->37, outer HMR guard half: all three improve by 0.25 per shot. Full paired two independent 512-shot histories: -505 paid, -438 CCX, -308 HMR, zero raw/absolute value, phase and public mask errors. Native KickMix 1.0.0 2048 full-tape sliced shots PASS with official sampler, not unmodified CLI. Actual generator, physical splice, KMB and logs in companion archive.

Broader profile: full #619 tape has 4026 13-literal AND-phase chains, 44286 paid sites (10 CCX and one CCZ each), mean paid 44196.689453125 on fresh 512-shot panel. 32 disjoint physical factor banks of 12 bits each. All 3994 consecutive same-bank occurrences have intervening value writes even excluding X; do not assume cached zero predicate valid. Whole paid region scan using exact affine coordinate forms and quadratic-plane interning: 306 repeated/linear-product queries; no live-span replacement admitted in this restricted model. These are not global lower bounds. Continue with projective locator support from #439/#586 and mask/objective #375, preserving legal-state and inherited stress contracts. Target exact cost-reducing nonlinear equivalence, not instruction count.

References:
- Khattar and Gidney, Quantum 9, 1752 (2025), https://doi.org/10.22331/q-2025-05-21-1752
- Kornerup, Sadun, Soloveichik, Quantum 9, 1636 (2025), https://doi.org/10.22331/q-2025-02-18-1636
- Amy and Lunderville, https://doi.org/10.1145/3704873
- Yang and Yuan, MBUndo, https://arxiv.org/abs/2611.02345
- Dumas and Grenet, https://doi.org/10.1016/j.jsc.2025.102523

No official 102400, submission, adoption or merge. Inherited stress defects unresolved. Preserve upstream Syed Asad Ali/Konrad Apache-2.0 NOTICE.
