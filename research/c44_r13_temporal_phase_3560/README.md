# C44 R13 B127 J5 7-bit: 3573 → 3560 paid/pass

Research only, 2026-12-05 JST. Parent is the user's Library archive GVQCC_B127_C44_R13_3573_Precision_PASS.zip; fresh official parent receipt was not recovered here. The NPZ is byte-identical. No Kaggle submission. New native KickMix, Lean execution, and official evaluator are not run.

## Measured serialized circuits
- 15 banks, 128Q, 3,560 unconditional CCX (old 3,573), HMR 1,646 (old 1,659).
- Instructions 494,945 (old 480,489), reduced from 822,581 by diagonal parity cancellation.
- Exact independent sequential audit: 51,810 transitions, 5,685,284 measurement coefficient/address comparisons, zero mismatches.
- Independent arbitrary-word polynomial audit: all 15 banks PASS on all 1,727 legal addresses and all 35 arbitrary initial word variables; zero value, scratch and phase differences.
- Rebuilt all 16 archive members from the original parent, SHA-256 matched 16/16.
- Changed banks (old→new): 0 256→254; 1 254→251; 2 233→232; 5 255→253; 7 255→252; 11 253→251. Each has the same HMR decrease.
- Reachable-only 3350 experiment rejected due to strict XOR failure.

## Temporal quadratic debt quotient
For each cut, take pure-address space V_t as kernel of the 35 free-word coefficient matrix. For each HMR debt d_j, use T_j = sum_{t after observation j and before cut} Q(V_t), where Q(V)=span{ab:a,b in V}. Exact representations repay the debt at earlier charts without changing values. For one new seed g=ab at the cut, Q(V+<g>)=Q(V)+span{gv:v in V}. Test every outstanding residual in its own quotient by T_j. Use one paid CCX for the chosen seed, retire with HMR and quadratic compensation, then retire the backwards-closure directions in reverse order. Public final values must lie in the full affine span. Candidate generation uses a basis factor times a single or pair-XOR factor. All new binaries passed strict independent coefficient replay; this is not a general lower bound.

## Coordinate transfer screen
All 550 2/3/4-bit coordinate partitions × 15 banks × 2 parents = 16,500 bank/split cases. R9 3225 group heads: cited (4,5,6)→(4,5,8) reproduces 135→120, best 3-bit split 90. R13 3573 heads: the cited split instead 152→183; (8,9,10) gives 120, (0,1,2,3) gives 73 (mixed rank 79). Rank reductions are not paid reductions. The R9 physical-fail parent is not promoted. Strict single-gate affine, global pure-address output transport, triangle factoring, and idle-cache screens did not save strict paid. Iteration on six improved banks did not save more.

## SHA-256
NPZ: b329b1fedb1b437d01c759eb0208d73d463b83a101397f263755ed5dcbfc7543
Circuit-only ZIP: 26bdabb12821b3235dc40557eb511ab1d5d81d9e0b928ae32d432a9f54c3b104
Complete source/evidence ZIP: 32c3fdf642e3306c0d62a6b1dd8b32db1d238c45560f478ae7cd92bac1a9d42a

The binary ZIPs and portable source/evidence are delivered in the originating ChatGPT response. This GitHub branch records the measured result and hashes; it does not contain those ZIP bytes. Native and Lean executable verification remain outstanding.
