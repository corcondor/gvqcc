# Arithmetic-defect whole-tape compiler (research only, NOT ADOPTED)

36Q parent f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4 was recovered from the user's Library and hash verified. Actual complete serialized child 84ef7ba568a4b0a841ec409d1e94a3deca3cb3cc4d812bbc84b2a6b34df7f56d. Original builder Syed Asad Ali; preserve Apache-2.0 NOTICE. Rebuild.py is an exact pinned delta, not the search compiler.

Algorithm: affine normalization of all arithmetic/diagonal blocks, rank-one pulses x -> x+dP(x) with virtual sign coordinate; P canonicalized by affine equation row spaces. Exact fusion via affine-subspace XOR and commutation via P_b Δ_db P_a and P_a Δ_da P_b. HMR transport transfers the erased coordinate into m_j d_j P, with independence of the erased control and exact classical guard requirements. Broader immutable scope guards tested, not adopted.

Measured: 2,275 blocks, 6 instruction-only rewrites, 768 arbitrary boundary and guard checks. 34,975 -> 34,932 instructions; 1,727 static paid unchanged, 1,432.75 expected paid unchanged. Two whole legal-domain paired CPU replay seeds 17 and 31, each 3,133,452 inputs, zero state, restoration, sign and all 46 raw rotation predicate discrepancies. Mean paid exactly matched 1432.754238456501 and 1432.7508169903354. Transport scan of 1,718 CCX/CSWAP gates found zero paid retirements; immutable guard scan also zero, 131072 diagnostic samples matched. No score improvement.

DQI: latest eligible <=285k full KMB not recovered, no new raw-syndrome decoder or complete DQI tape. Lean local laws source added; inspect CI status separately. No native KickMix/official evaluation/adoption/main merge/competition submission.
