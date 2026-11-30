# Chemistry: temporal affine quotient and physical rank exchange

Research only; do not merge or submit. Exact #421 parent archive GVQCC_3262_SSA_Bidirectional_Lean421_RESEARCH.zip, SHA256 2f33b75efcc76e730094f7eaa5ffe34aea24478e552491625c7ad69f9cf818b7. All SHA256SUMS entries checked. Same 15 KMBs, 128Q, 3262 paid/pass. #420 row-local dictionary is NOT the parent.

## Experiment results
- All 3262 CCX scanned for exact affine replacement using current physical rows other than target: 0.
- Temporal differential rejoin (up to 8 subsequent CCX): 39110 checkpoints, 36238 phase-clear, 31665 fail span inclusion, 4573 pass inclusion but fail exact rank equality; 2872 phase-blocked. 0 deletions.
- Event-SSA late phase repayment (16 subsequent CCX): 6389 nonzero-debt checkpoints, all fail quantum span inclusion; 0 deletions.
- All 3247 consecutive CCX pairs (2864 affine-only, 383 with HMR or phase gates): fixed-boundary quotient rank 2.
- Window lengths 2,3,4,8,16,32: 18687 total, 1985 rank-deficient (0,0,5,224,626,1130 respectively). Minimum quotient ranks 2,3,3,6,8,8. Five length-4 windows with rank 3 (no HMR), in banks 6,6,10,13,14 at [7273,7519], [9116,9259], [7716,7833], [7704,7929], [7413,7725].
- These have input and output affine span dimension 129 including constant, union 132 and common 126. All four original controls lie in initial span; no clean wire.
- Physical dirty rank exchange, full-right-factor kernel over all 128 input rows plus constant; 3932 tested left factors across five windows. Three cases give one signature, two give none. No 3-step exchange chain.
- Extended dynamic search allows previously acquired new coordinates as subsequent controls. First window completed, 4682 left factors, 5 states, 4 first-step edges, 0 second-step edges. Remaining four windows not completed (timeout). No general impossibility claim.
- Five complete candidate families serialized and independently replayed: each 3262 CCX, 128Q, 36570 reachable transitions, 3671628 phase-address checks PASS, identical to parent because no substitutions admitted. No new official KickMix or official score, no arbitrary-target proof.

## Architecture
Let A and B be input/output affine spans, C=A intersection B. For a 4-to-3 window at saturated width, dim(A/C)=dim(B/C)=3. The product relation ab=old+new is implemented by one dirty-target CCX in a reversible affine frame, without a new work wire. Search for a sequence of old-direction removals and new-direction acquisitions, preserving C, with both controls lying in the retained chart. Use all 128 physical rows to solve the full right-factor kernel for each tested left. The dynamic extension permits previously acquired B/C coordinates in controls. It is a restricted chart-exchange model, not a global synthesis lower bound. Fixed-boundary quotient rank is a lower bound on CCX in the supported tape model; a rank deficit is necessary, not sufficient.

## Reproduction
Exact executed sources and JSON receipts: GVQCC_421_Temporal_Rank_Exchange_Research.zip, SHA256 338c858874b4ce386380cf7fa18909a182bbf24be14fff5260ffba948d7b0b5a (owner's chat attachment; no raw tables or KMB). Verify the parent archive and use pass3 directory. Python 3.13 + NumPy.
```sh
python live_span.py /path/to/pass3 live_candidate
python temporal_rejoin.py /path/to/pass3 rejoin8 --horizon 8
python phase_rejoin.py /path/to/pass3 phase16 --horizon 16
python joint_window.py /path/to/pass3 joint
python hmr_windows.py /path/to/pass3 hmr_windows.json
python window_rank.py /path/to/pass3 window_rank.json --lengths 2 3 4 8 16 32
python rank_exchange.py /path/to/pass3 exchange window_rank.json
python dynamic_exchange.py /path/to/pass3 dynamic window_rank.json
```
The final command is partially executed only. Unmodified helper files from #421 retain upstream attribution. No data committed. See RankExchange.lean for 13 strict local lemmas: XOR cosets, extension closure, two-coset obstruction, CCX differential transport, HMR phase difference/repayment, dirty exchange. The numeric rank calculations and complete compiler are not formalized.

## References and next target
- Amy and Lunderville, Linear and Non-linear Relational Analyses for Quantum Program Optimization, POPL 2025, https://doi.org/10.1145/3704873 (nonlinear relational analysis).
- Wang, Tan and Cong, Quantum State Preparation Circuit Optimization Exploiting Don't Cares, ICCAD 2024, https://arxiv.org/abs/2409.01418 (reachable contract vs full unitary).
- Gidney, Halving the cost of quantum addition, Quantum 2018, https://doi.org/10.22331/q-2018-06-18-74 (measurement-based uncomputation).
- #417/#421 SSA timing; #420 row-local cache; #418 phase quotient. Do not repeat single-site fixed-dictionary screens.
Next: search charts not constrained to direct sums C+old+new (mixed graphs), or allow a changed intermediate observer boundary and jointly synthesize phase repayment. Prioritize 3260 and official cost, not model depth; do not adopt partial or score-neutral variants.
