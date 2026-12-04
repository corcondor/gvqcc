# C45 3215 — joint reachable-space quotient and HMR closure

Owner-uploaded archive: GVQCC_C45_3215(1).zip, 1,723,105 bytes, SHA-256 c1a5e099c103582069dd28db732bd254ebff3a1002d26eebc31101fa26193f83. Exact 15 KMBs plus NPZ pinned in baseline.json. The original archive itself is not present in this branch; the binary transfer from the local analysis container was unavailable. No submission or merge.

## Reproduction
Extract the original ZIP and run:
    python research/c45_3215_joint_quotient/replay_and_closure.py /path/to/extracted

Independent local bitset replay on 1219 addresses in both directions for all 15 banks: 36570 transitions and 3744768 individual HMR coefficient-address checks, no value, selection, scratch or phase discrepancy. 3215 CCX, 1536 HMR, 636241 instructions, width 128. This is not a native KickMix/official verification.

## Research findings
- All 3215 individual live affine product replacements fail. Removing one CCX and replaying the rest fails final state equality at all 3215 sites; the last-CCX-cut output-span relaxation also has zero hits.
- 116 rank-deficit windows of 3–6 CCXs across nine banks. No 2-CCX window deficit. Window boundary subspace geodesic synthesis using original controls, bounded multiplication-kernel search, address-split factors, and skip-plus-affine reconciliation did not yield an admitted replacement (631 skip trials).
- Six cuts in banks 1,5,7,11: (1,33782), (1,34126), (5,33174), (7,33820), (7,34082), (11,33797). At each, the live affine span U has dimension 128, desired output G dimension 47 (including the constant), and U+G dimension 129. The missing output direction is one-dimensional. Starting from G, iterative intersection of the quadratic span with U+G generates all 129 dimensions, giving 82 exact quadratic erasure recipes in reverse order.
- The obstruction is product generation, not phase cleanup. At these six cuts, a structured first-factor screen covering physical lines, pairwise physical-line sums, accessible original factors and low-address functions found no product supplying the missing quotient. Two-product attempts at (1,33782) and (7,33820), including paired multiplication-image solves for 199 and 197 first-factor candidates, found no accepted solution. These are limited searches, not a proof of global optimality.
- Future formulation: choose alternative intermediate spans and solve a low-rank Boolean quadratic representation of the missing quotient, or permit additional nonlinear intermediate directions before the measurement-only suffix. Preserve the joint two-direction contract. Do not count abstract rank deficits as paid savings.

## Status
Baseline remains 3215 paid/pass. No new reduced KMB, native KickMix, Lean, official evaluation, or score. No external competition submission.
