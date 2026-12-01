# DQI tower inverse and coherent zero flag (research, not submission)

Comparison reference: owner-reported Kaggle best 33.47371; exact authenticated full ZIP is still unavailable. #461 records its known q36c DQI identity 3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f. #488 is the latest accepted-for-research InvSqrt tape 4400707e (36Q, expected paid 1435). #493 has no accepted score improvement. No main merge, no substitute for the original DQI or chemistry, no submission.

## External references and transfer
- Matt Liston, QV2: https://www.kaggle.com/datasets/mliston/vqcc-milestone-generators-32-30740
- Independent QV2 verification: https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/log/2026-11-27-exp089-qv2-dqi.md
- December 1 frontier: https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/experiments/exp-107/README.md
- Andigu: https://andigu.github.io/projects/uncompute/dqi-reed-solomon.html (history recovery and homogeneous BM structure).
- Itoh–Tsujii tower inversion; #468 split-ANF dirty-cache principle. The present circuit is independently generated, not copied from these competitors.

## Actual local gate lists
Use GF64 in polynomial basis x^6+x+1, tower GF8 in x^3+x+1, embedding [1,14,23,34,21,19], extension relation u^2+u+5=0 (5 in GF8 coordinates).
Norm N(a,b)=a^2+ab+5b^2. Inverse (a+b+bu)/N, with zero mapped to zero. The GF8 inverse is quadratic. Complement its three input coordinates; schedule its first quadratic product into a clean output accumulator before other terms, and use that product to produce the zero flag with one additional CCX. No extra workspace. Dirty target fanout by reversible CX conjugation and HMR repayment of the quadratic intermediates.
- Inverse alone: 19Q, 21 CCX, 6 HMR, 207 instructions, SHA b7f2d55a62485a6aea761f7d988389c7ba8696dec61321b7d8898186e26e8c6a.
- Joint inverse and zero-flag XOR: 19Q, 22 CCX, 6 HMR, 208 instructions, SHA bd3586a1ac19c42c40f6921034b5b9320277a900d3307992e7ea697dc69ee702.
- Each independently replayed on all 64 input values x all 128 dirty target states x all 64 measurement histories = 524288 exact cases, zero restore/value/phase errors. The flag is an output; its eventual use and cleanup in a full decoder are not priced.
- A distinct reachable-state quotient search over 2794155 two-dimensional planes of 12 live linear forms found 4410 positive quotient groups, each with rank-one internal differences. The tested independent-coset construction needs 12 final products, no improvement over tower baseline; no claim of a general lower bound.

## Full raw-syndrome mathematical experiment (not a quantum circuit)
Independent C++ model of 70 syndromes over GF4096 and full 4095-position root/Forney/trace phase scan, 4096 synthetic inputs, weights 0..35. All 286720 rounds match projectively; zero degree, evaluator-tail, root/value and phase errors. Homogeneous BM removes 180043 inversions from the forward recurrence but raises multiplication count from 6772921 to 9317864. At illustrative 42/66 CCX prices this is +23194.5 per sample before reversible history/cleanup; reject wholesale substitution.
Exhaustive GF(2^24) tower norm on all 16777216 elements: one zero fiber element, nonzero fibers uniform. GF64/GF8/GF4 have 63/7/3 nonzero elements, fiber sizes 266305/2396745/5592405, zero misclassifications.
The norm flag adds only 1 CCX to this local inverse architecture. This does not establish that the existing q36c core has this layout, that the flag is live at every failing pivot, or that errors can be repaired by detecting the singularity alone. A real fallback pivot and reversible branch cleanup are necessary.

## Score discipline
DQI cost R(epsilon+) Q^2 T. At 316111.1348046875 paid, width-only 900→896 or 892 requires a complete equivalent decoder; no partial-module result is counted as a width change. The highest submitted raw DQI and native official verifier are unavailable, so no new full-package score is claimed.
