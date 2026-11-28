# Joint ghost phase: native kernels and fail-closed whole-tape admission

Pinned adopted Gray128-Reciprocal raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0 (900Q, 317994 static paid, 437614889 operations). This branch does not modify it.

## Native KickMix 1.0.0

The mask-to-covector transform is computed inside each KMB from 49140 public bits. For G=X²+lX+k, interpolate M(x)=trace_dual(E_x)/x on the nonzero field, and reduce M modulo G to u+vX. The compiler transports the resulting 24-bit covector through the inverse transpose of the known physical return frame. A fixed block grouping compresses the binary mask matrix; no synthesis decisions use test masks or verifier data.

| Kernel | Q (local) | paid | operations | native forward/inverse shots |
| --- | ---: | ---: | ---: | ---: |
| shared flag, original G | 49 | 24 | 151482 | 512/512 |
| phase only, original G | 49 | 0 | 151458 | 512/512 |
| shared flag, reciprocal G | 49 | 24 | 151479 | 512/512 |
| phase only, reciprocal G | 49 | 0 | 151455 | 512/512 |
| explicit simple-factor guard and joint phase, canonical P,V,dirty24 | 900 | 82 | 169024 | 1242/1242 |

All state, phase, scratch and mask checks clean. Original G=[3877,2089,1], reciprocal G=[2602,1301,1]. These are kernels; no verified physical payload ABI in the full 900Q tape. Original direct parity map had 589568/589897 classical binary entries; grouped synthesis uses 151386/151383 classical ops plus fixed clear/phase gates.

## Exact adopted-tape negative admission

Independent complete bit-parallel replay of the dense144 panel reproduces 68 restoration and 38 raw phase errors (70 union). 36 have both restoration and phase errors, two are phase-only; neither has a nonzero final syndrome delta. None of the 68 nonzero restoration deltas matches any of the 34 tested fixed quadratic recurrences (17 known source nodes in both orientations, normalized into the reported output coordinate). This excludes the simple fixed quadratic model on this panel, not all possible ghost or singularity mechanisms. It is not a valid operation to apply the ghost correction to these cases unconditionally.

Both phase-only cases have all-zero input syndrome. Replaying 144 zero-syndrome inputs with repeated and independently generated public masks gives 68 raw phase errors; a **diagnostic** replay with all HMR coins forced zero gives 0. All restoration/dirty/mask counters are zero in both. The forced-zero replay is not a legal verifier and does not establish a repair. Exact single-coin finite-difference propagation at one fixed zero-syndrome/mask input identifies 308 HMR outcomes that individually change the final phase at the all-zero-coin baseline; 80632 HMR sites, no final value first-order dependency. First unmatched effect at adopted op391576994, sourced from HMR q98 at op391576746. This is an exact sensitivity result for that trajectory, not a general phase polynomial or independent repairs for 308 sites.

#346 separately proves a collision in the original Gray128 before the final locator seam. An exact downstream-only repair cannot recover both distinct inputs once the distinguishing data is lost. The adopted candidate is a fixed reciprocal conjugation, so this structural obstruction transfers on the corresponding reciprocally transformed inputs and mask. A tagged upstream consuming multiplication or another genuinely reversible first-node chart is needed, not a phase patch fitted to saved samples.

The adopted full KMB is unchanged; full splice, new official 102400-shot verification and score improvement are NOT achieved. All native source and diagnostic receipts available in the accompanying archive. No main merge or submission.
