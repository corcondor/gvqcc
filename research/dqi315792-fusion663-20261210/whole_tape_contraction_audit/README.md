# Exact contraction screening — no new paid improvement

Original builder Syed Asad Ali; preserve original full Apache-2.0 LICENSE and NOTICE from #680. This is a restricted audit of the upstream raw parent, NOT the historical four-chart 315792 tape or the compact 315778 tape. The exact upstream parent SHA was recomputed locally: fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb (1,395,569,105 bytes; 900Q; 159,078,348 ops). No candidate was emitted.

## Measured results
- Canonical affine-plane product reuse (span membership, conservative branch joins and rebases): 318377 CCX+CCZ examined, 690 repeated canonical products, 690 solver calls, 2280 rebases; zero admissible CCX or CCZ removals.
- Within commuting groups, pool shared factors including the third nonzero line of each binary plane: 4131 groups, 265832 CCX, 2370 candidate factor groups, zero positive restricted rank gains. Related prior work #563; not a novel global rank result.
- New 99-product-block HMR sink screen: 333 blocks, 32967 CCX, no individual product admitted by the necessary support/dependency condition within a 5000-instruction suffix up to the next paid gate, scope boundary, or unsupported operation. Treat all input values as arbitrary; no sampled state assumptions. A hit would still require an exact recoverability and phase-repayment certificate. Zero hits here is NOT an impossibility theorem for global optimization.
- Vercel isolated exhaustive Boolean identity check: 131072 affine-plane cases, zero mismatches (local identity only).

Prior #324/#325/#327 already studied rank99 reductions; do not restart the same rank search or apply the sampled norm relation as an exact invariant. #585's factor-zero alternative requires actual affine offset and liveness certificates at a matching seam; no such splice was established here.

## Reproduction
Use #680's kmb.hpp and the pinned raw parent. Compile site_scan.cpp and hmr_block_sink.cpp with g++ -O3 -std=c++20 -I<directory-containing-kmb.hpp>. Run site_scan parent.kmb | awk '{print $1,$2}' > sites99.tsv then hmr_block_sink parent.kmb sites99.tsv. The exact local companion ZIP includes the other two scanners and the logs.

No new full tape, Native KickMix, official salts, Lean, score, merge, adoption or submission. No additional savings beyond the earlier #680 experiment.
