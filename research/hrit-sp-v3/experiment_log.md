# HRIT-SP v3 Experimental Log (r=12)

## Setup
- Controlled generation guaranteeing F2 corank ≤ 3
- Right pivot: combinatorial search for column set of size 3 such that bottom 3 × 3 rectangular minor has full rank over F2
- Verification equations: all degree ≤ 2 (non-vanishing of rectangular minors)
- Independent bundles (no cross-bundle unimodular sharing)

## Results

### Completeness (honest controlled instances)
- 300/300 success (right pivot found and minor check passed)
- Stricter corank ≤ 2: also 100/100 in earlier runs

### Soundness
- Invalid / random pivots rejected at high rate due to rank deficiency of the selected rectangular minor
- Degree ≤ 2 confirmed for all used relations

### Lightweight estimates (M=120, Short VOLEitH τ=11, k=12)
| Per-bundle bits | Signature size |
|-----------------|----------------|
| 747 (left Schur only) | ~13.88 KiB |
| 680 (current optimized) | ~12.90 KiB |
| 620 (aggressive right Schur) | ~12.02 KiB |

Public key: ~121 B  
SK: 32 B

## Connection to fiber-rectangle theory
- Rectangular minor non-vanishing ↔ independence / purity control used in measurement and Smith form analysis
- Controlled valuations and coranks via rectangular decompositions
- Schur staircase elimination of upper rows

## Next experiments
1. Systematic left + right Schur construction at full r=12
2. 1000-instance round-trip
3. Final collision Rényi-2 entropy and simultaneous MinRank cost
4. Push per-bundle toward 600 bit with full right-side compression

Code: `hrit_sp_v3_experiment.py`
