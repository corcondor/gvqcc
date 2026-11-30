# Chemistry 3262: differential history and joint value/phase quotient

Research only. Parent PR #421, commit a0c649638c56af79e4fb3142c730e4af9ee0cb1c, pass3 15-bank family, submission SHA256 a2e27d6d3d7f0ab1cbe73b8a8b39ee0fef51ba95dcb79aa4f5795b36d6618049. NPZ unchanged dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. No main change, merge, competition submission or paid gain.

## Experiments and exact limits
- On the 2438 forward/backward legal rows per bank, all 3262 original paid product increments are linearly independent modulo each bank's initial affine space. Endpoint rank increment sum = 455, a weak lower bound, not a construction or universal optimality result.
- 22137 past HMR quotient projections; 353968 past paid increment projections; 102112 later-cut phase-affine tests. No direct cache bypass.
- Formal product SSA: each CCX increment is a symbol. Collect both controls of every later CCX plus final wire values as linear consumers. For each HMR event sum its measured value and guarded Z/CZ corrections into one degree <= 2 Boolean polynomial. Intersect the value-consumer kernel with the polar (linear derivative) phase kernel; test the constant derivative on every basis vector. Sum rank 1893, joint kernel dimension 1369, zero derivative constant on all 1369 basis vectors. This quotient does not guarantee a realizable allocation or a CCX saving.
- New multi-coordinate architecture: choose earliest anchor i, require later p_j+p_i to be representable as one quadratic product plus affine remainder. Four homogeneous operand forms of rank <=3 suffice by alternating polar rank <=2. Search arbitrary-weight kernel support restricted to eligible later columns. 353968 pairs, 425 eligible differences, 3262 anchor tests, no solution. Next: simultaneous multi-anchor generator change and physically allocated time-local chart. Do not infer impossibility of general quotient resynthesis.
- Rebuild each contiguous X/CX/SWAP frame from its affine matrix using 4 pivot orders in direct and transposed directions. 5707 frames, 45656 exact basis-map comparisons, 84 replacements, 179 fewer instructions. Apply #421 SSA scheduler once more.

| family | paid/pass | loader Q | ops | unit depth | native reaction depth |
|---|---:|---:|---:|---:|---:|
| #421 |3262|128|301968|76610|1441|
| linear_out |3262|128|301789|76512|1441|
| iter4 |3262|128|301789|76211|1441|

Both new serialized families: independent 36570 transitions and 3671628 phase/address checks, zero errors; unchanged official local verifier PASS, 78016 shots each default and independent salt. iter4 submission SHA256 408b10b002dd7dc750ee260766a166b7d7052bc8fa61b3f15f3744b098110d5a. Chemistry cost remains 247459615.7063048, whole width 405Q, total Toffoli 13024. Unit depth is not wall-clock or official reaction depth.

## Reproduction
Source/receipt/native family archive: GVQCC_3262_Temporal_Quotient_Lean422_RESEARCH.zip, SHA256 66f2810e26158ed0cc99a6efd14526f85c7f6acd4e510c6dc00425a3517ed557, 55 files. Archive delivered separately; no KMB/NPZ committed. Use #421 parent pass3, Python 3.13, NumPy, KickMix 1.0.0, unchanged official verifier.
```sh
python live.py /path/to/pass3 results
python quotient.py /path/to/pass3 results
python delta.py /path/to/pass3 results
python phase_linear.py /path/to/pass3 results
python rank_history.py /path/to/pass3 results
python dual_consumers.py /path/to/pass3 results/dual_consumers.json
python linear.py /path/to/pass3 linear_out
python ssa_schedule.py linear_out iter4 --fast
python verify_native_extended.py iter4 --out iter4_independent.json
python /path/to/official_vendor/dfthcsos/verify.py iter4
python /path/to/official_vendor/dfthcsos/verify.py iter4 --salt temporal-quotient-cache-iter4-20261201
```
dual_consumers.py SHA256 6ce34b4ce825d2e64ea1aec8157fb1f06723a7ebffdbd67b818e0f73facba68d. The archive contains exact generator and per-bank proof receipts with hashes, not only this narrative.

## Lean
Proof commit b28f272bcee1cd91dd305bd848f37431d4feb710, https://github.com/corcondor/gvqcc/actions/runs/46531052834/job/142244750095 : pinned Lean 4.35.0, strict warnings-as-errors, 14 temporal-cache + 7 dual-consumer axiom audits PASS, no sorryAx. Abstract local identities only; not a formal proof of rank extraction, scheduling implementation, or end-to-end circuit.

## References
- Paradis, Bichsel, Vechev, Reqomp: Space-constrained Uncomputation for Quantum Circuits, Quantum 8, 1258 (2024), https://doi.org/10.22331/q-2024-02-19-1258 — space/time lifetime.
- Meuli, Soeken, De Micheli, Xor-And-Inverter Graphs for Quantum Compilation, npj Quantum Information 8, 7 (2022), https://doi.org/10.1038/s41534-021-00514-y — multiplicative structure.
- Liu, Zhou, Meng, Quantum Uncomputation of Clean and Dirty Ancilla Qubits, https://arxiv.org/abs/2608.09578 (2026) — dirty ancilla store/use.
- Yang, Yuan, MBUndo: Sound, Automatic, and Efficient Measurement-Based Uncomputation for Quantum Circuits, https://arxiv.org/abs/2611.02345 (2026 preprint) — measurement soundness.
- Patel, Markov, Hayes, Optimal synthesis of linear reversible circuits, https://arxiv.org/abs/quant-ph/0302002 — matrix synthesis. Prior internal #409, #417, #421.
