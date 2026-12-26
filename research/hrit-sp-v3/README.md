# HRIT-SP v3 Optimization Notes

Application of arithmetic fiber-rectangle theory (Smith forms, rectangular minors, purity control) to post-quantum signature design.

## Parameters
- N=256, r=12, e=6, c_max=3, M=120
- Independent bundles (no unimodular sharing across bundles)
- Schur staircase left compression + right pivot via rectangular minor non-vanishing

## Experimental Results (r=12)

| Item | Result | Notes |
|------|--------|-------|
| Controlled keygen + right pivot | 300/300 | F2 corank ≤ 3 guaranteed |
| Rectangular minor checks | Degree ≤2 | Bottom 3 rows × selected columns |
| Soundness | High | Invalid pivots rejected via rank deficiency |

## Lightweight Estimates (M=120, Short VOLEitH τ=11)

| Configuration | Per-bundle bits | Signature size |
|---------------|-----------------|----------------|
| Current optimized | ~680 | 12.90 KiB |
| Aggressive right Schur | ~620 | 12.02 KiB |

Public key remains ~121 B.

## Next Steps
- Full systematic left+right Schur construction at r=12
- 1000-instance round-trip completeness/soundness tests
- Final collision entropy and simultaneous MinRank cost recalculation

Grounded in fiber-rectangle series results on Smith valuations, rectangular minors, and purity.
