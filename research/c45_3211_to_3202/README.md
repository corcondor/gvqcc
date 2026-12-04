# C45: uploaded 3211 and independently verified 3202 instruction reduction

PR #639 already provides the official 3202 paid/pass parent. Its exact candidate ZIP was read from GitHub and independently replayed, rather than assuming the reported result. The NPZ is unchanged from that parent. For the rewritten binary, all 15 banks have 1219 legal addresses in both directions and zero output, restoration, scratch, or HMR-phase coefficient mismatches. ZIP serialization, decompression and CRC round-trip checked. This is not a new official/KickMix/Lean validation.

## Actual result

3202 paid/pass, 1526 HMR, 128 loader Q unchanged; 711491 -> 610083 instructions. Cancel self-inverse X/CX/CCX across gates when the read/write sets commute; phase gates are read-only and HMR is a read/write barrier on its own wire. Delete zero-valued CX and zero phase contributions on reachable states, cancel duplicate phase contributions belonging to the same measurement outcome. Candidate ZIP contains all 15 actual rewritten KMBs and the original NPZ of PR639. No paid improvement claimed.

## New paid research: exact nested-care rank completion

For uploaded 3211, the five difficult banks 0/1/5/7/11 were evaluated over 55 two-bit, 165 three-bit, 330 four-bit splits each (2750 frames total). The mixed table is D(x,y)^D(0,y)^D(x,y0)^D(0,y0) with all 35 output bits. For the legal prefix 0..1218, sorted low-coordinate care sets are nested prefixes. Prepend constant and high-coordinate bits. Process columns in decreasing care size: if the observed projection is in the projected previous span, complete it by the corresponding linear combination; otherwise add a basis vector with unspecified entries zero. At each step a new independent observed projection forces rank growth, and every future mask is a subset of the present mask, so unspecified extensions cannot change the next independence decision. This gives an exact minimum rank completion for this *mixed-plus-affine matrix*, not the physical circuit.

All five banks: current (4,5,6) split: 160 high columns, mixed rank 143, augmented rank minus 9 = 135. Alternative (4,5,8): 179 high columns, mixed rank 127, augmented rank minus 9 = 120. Difference 15 in mixed-plus-affine high quotient rank; **not 15 paid saved**. The actual high correction D(0,y)^sum(s_i alpha_i beta_i), tag forms, chip cover, Boolean generator synthesis and phase-erasable schedule must be included before any paid claim.

For 3211, 22 globally dependent paid products in banks 1/5/7, but no individual live-span substitution or measurement erasure accepted. In the 3202 parent the individual affine and measurement-erasure screen also accepted zero. Shared-control CCX pair factoring in commuting intervals accepted zero. The main obstacle remains producing the smaller nonlinear high subspace within 82 scratch lines, not gate-count cancellation.

No Kaggle submission, merge, or new official score.
