# Mixed dual gauge and direct terminal adjugate — 897Q (research only)

Follow-up to #665 and its two-RHS Schur phase precursor. This is the complete degree-17 two-RHS Bezoutian phase oracle, not a raw-syndrome DQI or a modification of the owner's 315072-paid circuit. Original ABI: 18 A evaluation words, 18 B evaluation words, 17 U words, 17 V words, 57 clean work bits; input 840 bits, Q=897. Target Tr(U^T H^-1 V), restore every input and reset all work/private bits.

## Mathematical change
At a scalar pivot, a=A(p), b=B(p), Btilde=B+(b/a)A, d=Btilde'(p), pivot=a*d. Retain v/a in the eliminated V word from forward shear until inverse shear; no extra word. C=a/d is both the generator update and the factor converting retained v/a to v/d; C=u/d is both the U update and the phase operand paired with v/a. Phase Tr((u/d)(v/a)) is Clifford CZ on live words. Measure each product and repay using its existing factors. The V normalization and restoration reuse the shear reciprocal. This differs from a separate magnitude solve/phase pass, but two independent RHS are still required.
At the final two active rows use H=[[a,b],[b,c]] and det=a*c+b^2; apply Tr(U^T adj(H) V / det), retain b across inversion, normalize U in place, and combine the determinant measurement debt from a*c and b^2. No scalar-pivot assumption within this final block. The preceding fifteen scalar pivots still require a,d nonzero. Not a total general decoder.

## Actual native comparison
| emitter | paid | CCX | CCZ | HMR | ops |
|---|---:|---:|---:|---:|---:|
| persistent T45 parent | 68340 | 67575 | 765 | 73491 | 2653371 |
| shared T45 | 67575 | 66810 | 765 | 72522 | 2605635 |
| terminal T45 | 66717 | 65997 | 720 | 71445 | 2566101 |
| determinant T45 (negative relative to terminal) | 67245 | 67245 | 0 | 72693 | 2695421 |
| mixed T45 | 65805 | 65805 | 0 | 70869 | 2583865 |
| block T45 | 65307 | 65307 | 0 | 70227 | 2598402 |
| reference T42 | 64362 | 63648 | 714 | 14586 | 1438416 |
| mixed T42 | 61860 | 61860 | 0 | 11694 | 1363891 |
| block T42 | 61368 | 61368 | 0 | 11142 | 1378358 |

Rank42 multiply-add is inherited #655/#309/#187, not a new tensor. Equal-kernel savings 2994 paid, 3444 HMR; 714 CCZ eliminated. Native KickMix 1.0.0: 128 matched inputs x 2 seeds (37,217) for each emitter, zero errors in restored input, scratch, private bits and phase. Construct another 128 full degree17 systems by lifting an alternating invertible 2x2 terminal generator through 15 regular pivots, independently verify dense Bezoutian target, run seeds 19,101. Reference and mixed42 each fail 71/128 phases per seed; block42 zero on both seeds. No value/work/private-bit failures on any of these tests. Constructed systems are not sampled legal DQI raw-S inputs. Earlier scalar singularities are not repaired. No general pivot selector or quantum public-mask covector connector.

## Reproduction and evidence
Best KMB SHA256 12a27c56d915661d7804899d654e3819d4be6ca5398282ddf348199093d1ee3c; reference42 87f0bc2aaa4db624120acc7c69074bfd1eac3241223407b4e2ee8fd16face8d5. Companion source zip GVQCC_897Q_dual_gauge_61368_sources_RESEARCH.zip SHA256 8ca61d941a47bfc13caa83e93191cc73c4dd7e35ea6b3a1d177c0aa2c0584d2b; KMB zip GVQCC_897Q_dual_gauge_61368_KMB_RESEARCH.zip SHA256 bac92a58e81f30cee804e4efdef349353d8f08407405947b8e88274d4cd0891c. Source companion contains all dependencies and exact native receipts. This PR records the actual mathematical implementation and receipt; not all upstream dependency sources or the KMB are embedded in GitHub. Preserve original Apache-2.0 LICENSE/NOTICE, including Syed Asad Ali and other upstream contributors.

python emit.py persistent
python fused.py shared terminal determinant mixed block
python rank42_fused.py
python native_check.py shared terminal determinant mixed block ref42 mixed42 block42
python alternating_check.py

The real raw-S application requires jointly supplying primal and mask-dual coordinates (not two numerator halves) and a reversible raw-S/phase/scratch contract; naive splice into #665 or the competitive parent is invalid. No new competitive paid, official evaluator, adoption, merge, or submission. Local Lean statements prepared; no claim until strict CI actually passes.
