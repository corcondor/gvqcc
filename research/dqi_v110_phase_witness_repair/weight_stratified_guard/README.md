# Native DQI weight-stratified audit and exact guard risk

A controlled examination of the score relevance and correctness of the Sparse24 branch in exact #385. Not a Kaggle result, not a candidate circuit, and not a standard hash-seeded run. No submission or broad correctness claim. The previous fixed-seed comparison and archived stress diagnostics are in the sibling routed_toeplitz_phase directory.

The official evaluator's statistical model is described in [Google Quantum AI, v2, benchmark II](https://arxiv.org/html/2610.23832#S3.SS2.SSS3). We use the official sampler and pinned KickMix 1.0.0. A point mass for the desired weight conditions the sampler on that weight only; distinct positions, nonzero GF(4096) amplitudes, public masks, and measurement randomness are otherwise untouched. The seed was fixed before execution. Both inputs are independently hash-pinned (#385 reconstructed from the #389 recipe).

## Exact conditional probability and scope

For a legal syndrome at distinct nonzero support x_i and nonzero weights e_i, the linear chart's recurrence residuals are Vandermonde observations with weights proportional to e_i x_i G(x_i). The quadratic G=X^2+1301X+2602 has no field root, verified by independent exhaustive polynomial arithmetic across all 4,096 elements. At most 35 support points and 68 residual words imply that every nonzero correctly restored legal syndrome yields a nonzero 816-bit residual.

Choose the greatest nonzero residual bit as the systematic Toeplitz pivot. Across the 24 output rows its coin indices are distinct; all other nonzero residual terms use higher coin indices in each row. With all other coins fixed, solve those 24 equations backwards. Every target hash has exactly the same number of preimages, and a hash of zero occurs with probability exactly 2^-24 for the active, correct, nonzero restored syndrome. The arithmetic script checks all nonzero residuals in a small 4×6 instance against all 512 seeds and recomputes the score-law scale. The four Lean theorems are local Boolean pivot/phase facts, not a formalization of the entire finite-field or quantum-circuit argument.

In the native tape, the versioned scope boundary is independently recognized by its unique 839-measurement fresh-coin run and verified classical targets. The streaming native runner reads the branch bit, syndrome, work bits, mask and phase just before that guard, and repeats the read at the end. No circuit instructions or seeds are changed by the read. Counter deltas price the guard's 22 paid gates per active shot. Sampled activation estimates the number of times the exact conditional collision risk applies; observing no collision is expected even when that risk is real. A previously bad phase can also be repaired, whereas incorrect data/mask is not fixed by this branch.

Reproduce with the official verify_submission_dqi.py module on PYTHONPATH alongside KickMix 1.0.0 and NumPy:
    
    python stratified.py adopted.kmb > adopted.json
    python stratified.py exact30_post.kmb --guard > exact30.json
    python risk_model.py adopted.json exact30.json

Fixtures are generated without any secret or verifier-specific seed. Only aggregate receipts are stored. Do not impute zero error in untested weights or interpret zero observed rare failures as a new confidence certificate.

## The 68 failures are low-weight, not high-weight

The diagnostic filename "dense" referred to the kind of stress fixture, not to the actual error weight. Using exact Berlekamp–Massey, evaluation at all nonzero field elements, and a Vandermonde solve that reconstructs every one of the 70 input syndrome words, we certified all 144 archived inputs in panel4 as legal. The 68 restoration failures are precisely four inputs at each weight 1 through 17. All four inputs for each weight 0 and 18–35 restore their data. This classification uses the pinned #385 archive's paired data outputs, not a guess from a truncated syndrome.

Then run 64 genuinely random official-conditional draws for every weight 1–25 on the native #385 post-DCE tape. Every one of the 1,088 weight-1-through-17 inputs has a value error, and 512 weight-18-through-25 controls have no error. These draws include fresh random support, amplitudes, masks and measurement coins, so the archived low-weight anomaly is not simply a curated support artifact. No claim is made that every possible low-weight input fails, nor that no high-weight input ever fails.

If every weight-1-through-17 lane fails and all other lanes pass, the published distribution predicts a 7.594% probability of at least one such error in 102,400 trials. Exact binomial averaging of the evaluator's repetition factor under that simple model corresponds to about 114 paid gates per shot at the Gray128 cost scale. Weight 17 alone accounts for 79.57% of that weight mass (~91 paid-equivalent). These are diagnostic sensitivity estimates, not a license to raise the gate count or a claim that a low-weight fallback's paid cost is proportional to rarity. A coherent quantum-controlled fallback still has a physical cost and must retain data and phase. The resulting priority is to preserve the small-degree decoder path, focusing on weight 17 first for score and keeping weights 1–16 in correctness tests.
