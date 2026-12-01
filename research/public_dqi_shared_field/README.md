# Public DQI transfer audit (2026-12-01)

Owner's score reference: 33.47371 (owner reported). Exact authenticated q36c package and official local runtime remain unavailable; #490 recovery CI failed. No new official measurement or submission.

## Public evidence
- Acceleratorer: https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/experiments/exp-107/README.md ; observed leader 34.95734, not an independently measured leader component cost. Public DQI 6f78ecdd at Q900, cost 305033672024 (published receipt; other historical panels had four errors). 
- Rithvik's Apache-2.0 generator reproduced by Acceleratorer: https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/evals/2026-11-30-exp102-rithvik-dqi-source.json ; Q890, 327945.96889648435 Toffolis, official zero-error cost 309448968240.57715. Narrower but more expensive.
- Original q36c official default DQI receipt in #461: Q900, T316111.1348046875, one failure, cost 306423123329.58777. At the published zero-failure repetition factor 1.1912604648115832, the *counterfactual* cost holding T fixed is 305022264877.43474. 6f78ecdd is slightly higher under equal zero-error assumptions; neither is adopted.
- James Barlow's Apache-2.0 independent Rust simulator: https://github.com/manwithacat/kickmix-engine . Published DQI benchmark on 55.8M-op circuit: 36.7 s to 5.9 s warm at 6 workers/threads, memory 9211 MiB to 388–389 MiB. Not measured on our circuit. Official verifier remains the reference. Useful for resolving the #447 memory bottleneck only after matching all fields; does not remove the need for the official runtime and source files.
- Gu et al.: https://andigu.github.io/projects/uncompute/dqi-reed-solomon.html ; shared multiply-add path with conditional swaps, triangular syndrome-to-evaluator transformation, and direct trace phase. This is a research-paper example, not a leaderboard donor. Published peak 1837Q and approximate failure cases, so not directly competitive with 900Q.
- Nasir Ali: https://github.com/nasir26/vqcc-kaggle ; public flip-graph study; motivates a separate multi-bank shared-factor experiment. The single field tensor and existing #311/#316/#321 are not counted as new.

## New local experiment
Over GF(8) = GF(2)[x]/(x^3+x+1), synthesize (a1,...,am,b) -> (a1*b,...,am*b) using a common multiplier bank. The initial six products per bank use diagonal and pair-sum decomposition. Random shared-axis exact flips and merges, 10,000,000 attempts per m, deterministic seeds, 100 restarts, exact bilinear basis certificate for every accepted best decomposition.

| Banks | Initial rank | Best rank | Actual flips |
|---|---:|---:|---:|
| 2 | 12 | 12 | 277180 |
| 3 | 18 | 18 | 371171 |
| 4 | 24 | 24 | 416555 |

No paid reduction found. This is a bounded search, not a proof of optimal rank. No DQI circuit splice. 
Reproduce: g++ -O3 -std=c++17 flip.cpp -o flip; ./flip 2 10000000 33001; ./flip 3 10000000 33002; ./flip 4 10000000 33003.
The Lean local Boolean and score ordering laws are independent of a full circuit proof.
No main merge, no submission.
