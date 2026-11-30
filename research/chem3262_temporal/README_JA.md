# Chemistry 3262 / DQI v5 temporal co-design — research only

## Status and pinned parents

- Chemistry parent: actual 15 x 128Q KMB family, 3262 unconditional CCX/pass, 302078 ops, NPZ SHA-256 dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. Direct continuation of #408's no-command-growth variant from GVQCC_Temporal_Paid_Depth_Codesign_RESEARCH.zip (time_no_overhead/dfthcsos). Never use the old 3262.5 loader.
- DQI parent: GrayTransport Integrated v5, raw SHA-256 53af3b2fc9285a3ffab0deab4f42ad822725f30c175422e0412d69fc8f355b6a, 900Q, 498765929 ops, 317958 static paid. #415 was DQI, not Chemistry. Respect AGENTS.md, no submission or main changes.

## Actual measured results

Chemistry model = exclusive quantum-wire resources, classical read/write hazard order, unit gate delay, all-to-all connectivity. Sum across 15 banks; not wall-clock time or official reaction depth.

| Variant | CCX/pass | Ops | Model depth sum |
|---|---:|---:|---:|
| Original 3262 | 3262 | 302078 | 132300 |
| #408 no-growth | 3262 | 302078 | 109602 |
| New first pass | 3262 | 301970 | 81040 |
| New second pass | 3262 | 301968 | 80514 |
| Separate depth-priority #408 descendant | 3262 | 337765 | 70300 |

First and second passes each passed the actual local official Chemistry verifier with default salt and fresh independent salt, 78016 shots per run, same 247459615.7063048 task cost, 13024.0 total Toffoli, 405Q whole chemistry and 1441 official reaction depth. Second-pass submission hash b95ea2c8fdfd0625d59e4e24d2bb4b04c7871f076dc8f693128dc727b4b1d4f7. Independent packed interpreter checks 36570 transitions and 3671628 HMR coefficient/address pairs, zero discrepancies for each variant. No paid or score improvement.

DQI: 4025 ten-CCX chain + CCZ + ten HMR/CZ pairs matched in the actual v5 suffix. Conservative scope-aware ternary propagation proved the ten work lines zero at each active entry. Reassign the ten internal nodes to a balanced three-root forest on the thirteen leaves; preserve operand arities, guards, HMR destinations and count. All 4025 compute-only local CCX critical paths 10→3, no additional gates or width. New raw SHA-256 5dba54c11a730af0212914c47c10a0a5b7be19deb169a87756c5a49529d61b76. Ordinary/fresh 512+512 full C++ replay byte-identical to archived v5. Additional 512+512 captured, 144+144 dense, 144+144 zero all byte-identical too. Existing dense 68 restoration errors per history and zero-phase errors (68/66) remain. No new native official DQI or score result.

## Optimization recipe

1. Keep semantics and scheduling constraints distinct: read-only accesses commute; XOR updates sharing a target commute only if both controls remain invariant; reset/SWAP exclusive. Include classical guard write/read dependencies and fix chronological HMR order so each coin retains its slot.
2. Construct virtual zero-duration join nodes between incompatible resource access runs. Back-propagate critical path lengths and choose ready gates by priority, comparing at least critical-tail and earliest-start heuristics. Compare lexicographically (paid, unit depth, instruction count), also record weighted latency sensitivity (paid,HMR,free = 10,10,1 and 10,50,1).
3. In commuting runs, cancel identical involutions. For common CCX controls, dirty-pivot fanout uses CX(pivot,target), one CCX on pivot, CX(pivot,target). This is a safe cost-reduction template, not a successful 3260 reduction here.
4. DQI: check each exact 31-operation physical block and clean-entry precondition; merge shortest-height leaf trees until three roots remain, CCZ the roots, repay each node in reverse topological order via its original HMR slot and updated CZ controls. Do not reuse a measured control before its last consumer. Check full circuit outputs against both histories plus stress panels.
5. Future paid template (not admitted): if product ab is invariant through two guards g,h and a clean live work line can persist, compute ab under g∨h and use it under the original guards. Cost saving is P(g∧h) before any extra gates; not assume independence. A valid splice must prove the shared factor, scratch lifetime, all phase debts, unchanged guard versions, and actual global cost. Do not just add projected detector savings to v5.

## Literature and cross-PR map

- Maslov, Dueck, Miller, Negrevergne, *Quantum Circuit Simplification and Level Compaction*, arXiv:quant-ph/0604001 (https://arxiv.org/abs/quant-ph/0604001): template movement and circuit level compaction. Here generalized to explicit classical/HMR hazards.
- Amy, Maslov, Mosca, *Polynomial-Time T-Depth Optimization of Clifford+T Circuits via Matroid Partitioning*, arXiv:1303.2042 (https://arxiv.org/abs/1303.2042): distinguish non-Clifford count from layer depth; not equating T-count with KickMix paid.
- Gidney, *Halving the cost of quantum addition*, Quantum 2, 74 (2018), https://doi.org/10.22331/q-2018-06-18-74: temporary logical-AND measurement-based uncomputation. Used as motivation for reverse cleanup.
- Patel, Markov, Hayes, *Optimal synthesis of linear reversible circuits*, QIC 8 (2008), https://arxiv.org/abs/quant-ph/0302002: linear frame factorization for further CX reduction.
- Kissinger & van de Wetering, *Reducing the number of non-Clifford gates in quantum circuits*, PRA 102, 022406 (2020), https://doi.org/10.1103/PhysRevA.102.022406: nonlocal phase transport; actual HMR/guard semantics require separate proofs.
- Prior internal theory: #408 local depth, #409 rectangular observer/phase laws, #410 time-dependent adjoint, #412 guarded composition, #415 finite-field seam.

## Reproduction

Use the previously provided 3262 #408 reproduction ZIP and the separately delivered source/receipt bundle for parser, independent verifier and DQI patch sources. Python 3.13, NumPy, KickMix 1.0.0, official pinned dfthcsos verifier with reference data; do not upload raw factorization data. Exact scheduler SHA-256 1090259d1c127ae83d9a829733237ed4460b239f7f0d64388087c0d31022411f.

```bash
python temporal.py /path/to/time_no_overhead/dfthcsos pass1 --fast
python temporal.py pass1 pass2 --fast
python verify_native_extended.py pass2 --out pass2_independent.json
python /path/to/official_vendor/dfthcsos/verify.py pass2
python /path/to/official_vendor/dfthcsos/verify.py pass2 --salt temporal-iter2-20261201
g++ -O3 -std=c++17 balanced.cpp -o balanced
./balanced /path/to/v5.kmb balanced.plan
python apply.py /path/to/v5.kmb v5_balanced.kmb balanced.plan
```

Verify parent/candidate hashes and all eight panel outputs. Lean sources formalize local commutation, contextual exchange, AND tree reassociation/permutation, fixed-coin HMR phase and union-guard cost, NOT parser, scheduler or end-to-end KMB correctness. See actual strict CI logs; do not treat pending runs as PASS. No raw circuits/NPZ committed. No score-qualified replacement.
