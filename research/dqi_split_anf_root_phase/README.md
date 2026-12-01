# Split ANF root-list phase: research, not submission

Anchor: #461 q36a, official default score 33.473033, DQI 4b572141. No replacement or score increase is claimed.

New phase architecture: Boolean Mobius transform of the arbitrary classical 12-bit-address/12-bit-value mask; split the address into 4+8 bits; share low-address monomials multiplied by the error magnitude bits, then sweep the high monomials. Borrow other root registers for dirty cache, cancel their unknown contribution with a two-pass phase echo, and erase clean products by HMR with guarded CZ. Restore every root wire, every mask bit, and every clean scratch. Mask includes an extra zero-address row in this independent ABI; map the actual official mask convention before considering a splice.

| Q | roots | static and executed paid | ops | independent replays | errors |
|---:|---:|---:|---:|---:|---:|
| 892 | 35 | 28,315 | 3,642,454 | 2,048 | 0 |
| 896 | 35 | 28,175 | 3,605,774 | 8,192 | 0 |

896Q = 840 root/value wires + 49 clean cache + 7 clean scratch, with 131 borrowed dirty wires. SHA-256 25b689cdd10dcff5ae2baa06df30d00eb8b18f477538fe169ef5b42128b29613. Reproduce with python phase.py --clean-slots 49 --lanes 4096 --out phase896.kmb. Two independent HMR/mask panels cycle all 4096 addresses in each slot. This is a full root-list phase stage, NOT a full decoder. The phase input is not the current physical decoder boundary, so comparisons to #455/#458 cannot establish savings.

Bridge experiment: inversionless BM, GF(4096) trace/GCD root splitting, evaluator and batch inversion, reconstruction of all 70 syndromes. 2048 cases, weights 0..35, zero phase, value or syndrome failures. The direct bridge needs an average of 10,113.5 counted field multiplications for root splitting and 2,126.81 for magnitudes (in addition to BM). These are classical reference operations, NOT a quantum resource lower bound; straightforward reversible translation is uncompetitive. Reject this bridge and preserve q36a. Do not confuse the classical end-to-end check with a serialized end-to-end quantum circuit.

Research references: James Day's destructive quotient and deferred phase return (https://github.com/jday96314/QuantumAI-archive/blob/main/initial_experiments/6/agent14/destructive_quotient.py); measurement-based uncomputation (Gidney 2018 https://doi.org/10.22331/q-2018-06-18-74); source reconstruction route of Tony Li's Apache-2.0 generator v2, independently reproduced at https://github.com/Acceleratorer/quantum-circuit-compilation-clean/tree/main/experiments/exp-069. These motivated the architecture, no external code copied. Exact q36a DQI was not recovered in the current environment: inspected three local archives with differing SHA-256 and public Kaggle download failed DNS. Never substitute those circuits.

Lean proof scope: Boolean ANF evaluation, phase echo, HMR repayment, restoration, fold composition, resource identity. Not a full-circuit proof. Strict CI and independent replay are separate. No merge, submission, or leaderboard improvement.
