# Chemistry 3262: SSA-aware bidirectional scheduling (research)

Parent: PR #417 (6c3ae4034b6640258b2f2e98448b06673b9ff8c5), second-pass 15-bank chemistry family. Target is the verified 3262.0 paid/pass chemistry branch; this is not the DQI v5 artifact.

## Measured comparison
| Metric | Parent #417 | SSA candidate |
|---|---:|---:|
| Unit-resource model depth, summed over 15 banks | 80514 | 76610 |
| Instructions | 301968 | 301968 |
| Angle CCX/paid per pass | 3262 | 3262 |
| Official reaction depth | 1441 | 1441 |
| Maximum angle qubits | 128 | 128 |
| Maximum classical slots per bank | 1 | 57 |
| Official task cost | 247459615.7063048 | 247459615.7063048 |

All 15 banks improved model depth; 9 selected backward scheduling; 90 trials across 15 banks. All 1506 HMR events retain separate SSA identities before coloring. Candidate official submission hash a2e27d6d3d7f0ab1cbe73b8a8b39ee0fef51ba95dcb79aa4f5795b36d6618049. Official local verifier PASS, default and salt ssa-bidirectional-20261201, 78016 shots each. Independent interpreter PASS on 36570 transitions and 3671628 phase-address pairs. NPZ unchanged (dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988). No paid/score improvement or change to main/submission.

## Mathematical recipe
1. Give every HMR event a fresh version; rewrite every guard to its latest reaching definition. Do not change the quantum reset or phase expression.
2. Form a commutation-aware DAG from read/write/reset conflicts; use zero-duration joins between incompatible access runs. SSA removes false classical write-after-read/write-after-write dependencies. Dropping the global HMR order is valid only for independent measurement events with event-associated coins; seeded traces need not match.
3. Compute successor critical lengths by reverse topological dynamic programming. Try forward and backward list scheduling, with exclusive quantum-wire resources and ready-list lookahead. For backward scheduling reverse dependency edges and sort by reversed finish time, preserving zero-duration joins. Verify every DAG edge after serialization and exact SSA operation multiset.
4. Recolor classical slots by last use. Maintain live-name-to-slot injectivity. Never overwrite a still-live result. Compare actual serialized KickMix reaction depth first, then model depth and instruction count; retain parent if no improvement.
5. Independently verify legal transitions, phase coefficients and work resets. Run official default/fresh verification. Record classical-space tradeoff.

## Reproduction
Use the accompanying source/receipt archive containing ssa_schedule.py, temporal.py, native_kmb.py, verify_native_extended.py, final 15-bank KMBs, unchanged NPZ, and all receipts. Extract the #417 final_3262 parent directory from its research archive. In Python 3.13 with KickMix 1.0.0 and NumPy:

```sh
python ssa_schedule.py /path/to/final_3262 pass3 --fast
python verify_native_extended.py pass3 --out pass3_independent.json
python /path/to/official_vendor/dfthcsos/verify.py pass3
python /path/to/official_vendor/dfthcsos/verify.py pass3 --salt ssa-bidirectional-20261201
```

Generator SHA256 c7c77dd49865a6c81c7b4b6fcf18465cc6d3816612e9b79374a14b0579d206a4.
Schedule receipt SHA256 bb77b60e80b7b62aa75b6030f8bf5e0e1403908ebd792ae9bcef4856af8990fe.
Independent receipt SHA256 24e37ee438c0f25e57c184a4f52acdec4d75bae376ee2eb129ca8fb96cdcee5b.
Both official JSON receipts have SHA256 9a61225812fd576f768fc7aaed6d9807498e47560b9851896f5d409056e3a0d2.

## Formal verification
Lean 4.35.0 strict workflow run 46526509499, job 142228844436, proof commit fe718489ec9fd56036be69cf01afa059c7294770: 13/13 axiom audits PASS; no sorryAx. SSATemporal.lean proves independent reset+HMR+phase exchange for different quantum lines and classical destinations, renamed guards, coin swap involution, live-register reuse/allocation, and critical path lower-bound identities. It is not a proof of the full Python implementation or official evaluator. Reordering HMR changes which RNG draw is attached to an event; do not claim identical seed-index histories.

## Literature
- Itoko and Imamichi, Scheduling of Operations in Quantum Compiler, QCE 2020, https://arxiv.org/abs/2011.04936 — commutation-aware job-shop/constraint scheduling.
- Guerreschi and Park, Two-step approach to scheduling quantum circuits, Quantum Sci. Technol. 3, 045003 (2018), https://arxiv.org/abs/1708.00023 — dependency and shared-resource scheduling separate from hardware routing.
- Fowler, Time-optimal quantum computation, https://arxiv.org/abs/1210.4626 — measurement/feedforward latency as distinct from total gate count.
- Maslov, Dueck, Miller, Negrevergne, Quantum Circuit Simplification and Level Compaction, IEEE TCAD 27 (2008), https://arxiv.org/abs/quant-ph/0604001 — moving/canceling gate templates and layer compaction.
- Gidney, Halving the cost of quantum addition, Quantum 2, 74 (2018), https://doi.org/10.22331/q-2018-06-18-74 — measurement-based temporary AND cleanup.

## Next target
Optimize actual reaction depth and paid, not merely model depth. A shared nonlinear generator must demonstrate lifetime overlap, correct phase repayment, and a lower serialized cost. No accepted 3260 candidate from this work. DQI is unchanged in this experiment; do not transfer the 3262 result or its classical-storage assumptions to the DQI tape.
