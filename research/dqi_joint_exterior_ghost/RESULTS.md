# Joint exterior phase, exact paid guard, and quadratic/cubic ghost chart

Research only; no official score or submission. Adopted full raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. #357 raw 5b2a4ab674b8eeb2191519e0c31e59110e70cd5c91b0cb1a912ba4dfd6d32048. New full 900Q raw 216878fef01208a320e9f19aa98e5a8e418ca114996938975884ef810619cfc1; zstd 1fecd9ff69c91d737f68bbfb9029be9d0e9d6cff1af9625609e1cd7546b93816. Static paid 317994->317970 (CCX 311200 unchanged, CCZ 6686->6662, CSWAP108 unchanged), 611542703 instructions, 994798 classical bits, 80632 HMR. Six 8-CCZ conditional cubic blocks lowered to four slots each using decomposable exterior 3-forms and exact degree<=2 Boolean corrections. Exhaustive emitted local bitwise gate checks: 6*256*128=196608, no discrepancies. Not native SDK.

Combined exact classical gauge objective (retain #357 candidates, add eight anchors); do not sum overlapping #358/#360 improvements. Actual full independent bit-parallel replay:

| panel | n | adopted paid | #357 | joint paid | joint value/phase/union |
|---|---:|---:|---:|---:|---|
| ordinary |512|161837651|161837321|161836738|0/0/0|
| dense |144|45518308|45518253|45518132|68/39/70|
| zero |144|40458077|40458022|40457901|0/68/68|
| batch165 |512|161856322|161855970|161855442|0/0/0|

Total executed paid 409670358->409668213 (-2145); CCX 400974071->400972121 (-1950), CCZ 8556319->8556124 (-195). Relative to #357 -1353 paid, no increased lane, no new union failures; three dense phase lanes change, phase count 38->39. No new failures on ordinary/batch165; inherited dense/zero failures remain. Additional 173927814 instructions relative to adopted. No claim of official verification or score.

## Fixed quadratic and cubic ghost CRT chart

Use GF4096 modulus 0x1053. Existing G2=X^2+1301X+2602; example G3=X^3+X+7, checked root-free at all 4096 base-field values. G3 is a constructed test factor, NOT an identified physical Gray128 ghost. G=G2*G3 has low-to-high coefficients [1571,274,1298,2603,1301,1]. For a 70-word sequence S, first apply descending recurrence residual d_j=S_j+sum_{k=0}^4 G_k S_{j-5+k}; then change the initial 5 words by the inverse CRT basis matrix. This is an exact reversible linear chart with (u3 in 36 bits, u2 in 24 bits, r in 780 bits). Pure G2 and G3 sequences map to their own components, with residual zero. All 840 basis vectors checked against an independent field reference.

In GF(4096^3), choose scalar a with top bit fixed 1 and 35 fresh HMR random bits. Shared systematic shear h=u3+a*embed(u2)+T*r, T independent 36x780 binary Toeplitz (815 fresh seed bits). Preserve u2 and r; undo shear and chart after applying zero phase. Pure nonzero degree2 or degree3 component cannot hash to zero; mixed ghost without r has collision probability <=2^-35 (at most one scalar), nonzero r <=2^-36 under independent fresh seeds. This does not preserve every element of the 60-dimensional direct sum deterministically. Generalize to fixed coprime root-free factors with width >=max component dimension and independent nonzero scalars. For physical distinct roots, G(alpha)!=0; Vandermonde proves residual nonzero for nonzero weight <=35. No applicability claim for unknown quantum coefficients or actual lost upstream information.

Actual standalone KMB generated from adopted register header: 900Q, 34 CCX, 109251 instructions, 884 HMR, 22663 CX per CRT chart, 31008 shear CX per direction, raw SHA256 733d40f435ea5208e0153fb9d6b450a3bdd30f2b0e7d6f94d654bda2c048e06a. 512 independent bit-parallel serialized readback cases (64 each zero, pure quadratic, pure cubic, mixed, arbitrary, physical w1, w17, w35+ghost): zero value/phase/dirty discrepancies, no sampled collision. Compared to #361's 54-paid guard, 20 fewer paid but lower collision confidence. It is a local kernel, not a replacement of #361 or full decoder; actual cubic factor, live seam, full paired replay and native SDK must be established. Do not count the 20 as whole-circuit savings. Source/receipts in accompanying archive. No main merge.
