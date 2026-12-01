# r3262 handoff and canonical quintic-phase search — research only

Official score reference #447/#449: 33.343589, 24e9d894b98af548… DQI and cd60b936c9354d85… InvSqrt. Exact binary not recovered. #447 measured memory failure with ~496M instructions; no official score improvement from #443. Do not substitute any diagnostic parent for r3262. Request SHA-pinned authorized artifact/reproducer. Main/adopted/submission unchanged.

## Actual diagnostic tape extraction
Pinned v5 SHA 53af3b2fc9285a3ffab0deab4f42ad822725f30c175422e0412d69fc8f355b6a and older owner archive DQI 2545a84896ba44152eab0db6856a056d23f60869c60fac8e7d1a8788c51e88dd (not r3262).
Nine 3-CCX+CCZ phase blocks extracted from each. 18 physical blocks, 11 distinct normalized lists. Under local clean-three-scratch premise, independent Boolean truth-table replay for all 64 assignments ×8 coins: data restoration, zero scratch, measurement-independent phase. Each is the same degree-five phase up to a permutation of its six input coordinates, no quadratic correction needed. Proof.lean checks normalized concrete gate lists, permutation, degree and four local Boolean laws, not source extraction, scratch liveness in the complete tape, the C++ search, or decoder correctness.
A fresh instrumented 512-lane v5 full replay on the archived ordinary input matches 161837211 paid, all five counters zero; most six-variable supports nearly full or full. Not universal proof, no new candidate.

## Paid-only synthesis and rejection
Search 3-paid circuits with two AND products and final CCZ plus arbitrary free quadratic phase on expanded coordinates. 651 two-planes of six input linear forms. For each of ten phase representatives, independent-product case tested 138880 top-degree-compatible configurations / 10240 quartic-filter survivors; nested second product, plain final pair: 8888320 configurations each. For the canonical order (truth f2a81c6e84ec6ae6), nested second product and final pair containing first product: 53329920 configurations. No witness. Other physical functions are permutations of the canonical function. These are restricted explicit circuit families (not an unrestricted lower bound). In particular no claimed saving of 18 paid. 
Separate versioned classical guard abstraction: v5 and older DQI each 36 candidate paid-gate guards, no known-one simplification. Physical v5 guard variant 0cc5953e235c86556eb5a3d1b0c1b5d618508bc35a77ce5e8958f22c1b8645f4, ordinary 512 replay identical including paid (161837211); rejected. Do not use as candidate. No other panel or official claim.
#448's 32332-paid streamed dirty dictionary and #446 trace relations are donors/analysis, not connected full-circuit savings. New score, paid reduction and width reduction all unachieved.

## References and scope
Khattar/Gidney, Rise of conditionally clean ancillae for efficient quantum circuit constructions, Quantum 9 1752 (2025), https://doi.org/10.22331/q-2025-05-21-1752. Inspired guard-conditioned scratch and test of different compute and phase architectures, not a guarantee of savings. #445, #446, #448, #449. 
Reproduction archive separately supplied; no raw user full circuit, fixture, or submission committed. No transfer of these local results to official score without exact r3262 binary and native official checks.
