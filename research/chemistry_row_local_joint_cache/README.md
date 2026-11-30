# Chemistry: row-local joint cache resynthesis

Research only, not adopted. Per owner request, **instruction count is excluded from the Chemistry optimization objective and rejection criterion**. Optimize CCX/CCZ/paid, keep width and correctness as constraints. Do not change main, adopted artifacts or competition submissions.

## Baseline and structure

Parent: exact #413/#416 3262 CCX/pass, 128Q ANGLE, 302078 instructions, unchanged NPZ SHA256 dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. On each of the ten wired banks, two groups of four terminal cache products have support on a single low-address row. Write c_i = l*h_i. Dropping a subset changes the output by l*H. Compute the kernel of restriction outside l's support on the span of the retained caches and projected terminal atoms, then quotient the output residual by its row-supported subspace. Each remaining independent residual direction can be implemented as one product l*h using the pure-high basis (rank 76 on the relevant 76 high addresses). The residual rank is a lower bound on extra product directions **only with the retained chart and projected atoms fixed**. It is achieved by the new compiler; no global multiplicative-complexity lower bound is claimed.

## Executed experiments

- Five banks 2/4/6/8/12: 46 cache deletions, 4753 quadratic products per deletion, 40 feasible for whole-output span. This is algebraic feasibility, not a paid-count result.
- 46 projected-atom output-span trials and basis-pair correction scans, ten fixed-left/full-right-kernel trials (5147 left factors): no saving.
- Bank 2 joint DAG flip walk: 400 shears, 4188 group tests, four exact legal truth-table checks, no paid reduction.
- 1053 paid products in priority five banks: full-output observability-care masks, all 1219 rows care, no affine substitute.
- Ten banks, 20 support rows: 15 three-bit linear encodings and 10 fixed-side choices each, 3000 exact one-sided linear systems, zero solutions.
- Five banks, ten rows: 150 linear encodings and 160 random nonlinear 2-to-1 encodings, 310 two-sided linear-relaxation systems, zero solutions. The independent cross-term coefficients are relaxed, so failure rules out only the tested encoding/fixed external-factor model, not all nonlinear circuits.
- Six banks 2/3/4/6/8/12: 180 cache-subset resynthesis trials; none reduced paid. Physically emitted the selected six KMBs and independently replayed all 15.

| Bank | Parent CCX | Candidate CCX | ANGLE qubits |
|---|---:|---:|---:|
| 2 | 213 | 233 | 127 |
| 3 | 212 | 231 | 127 |
| 4 | 213 | 231 | 127 |
| 6 | 213 | 232 | 127 |
| 8 | 205 | 224 | 127 |
| 12 | 209 | 229 | 124 |

Complete 15-loader candidate: 3377 CCX, zero CCZ, max 128Q, 417835 instructions; 36570 reachable forward/reverse transitions and 3649686 HMR coefficient/address checks, zero discrepancies. Bank 12 freed four physical cache lines. Retains parent five-tag precondition, not arbitrary-target correctness. No official KickMix, score, submission or adoption. Reject on paid, not instructions. Baseline remains 3262.

## Reproduction recipe

Owner-only local archive: GVQCC_Chemistry_RowLocal_JointCache_RESEARCH.zip, SHA256 12bee3b38b4d3f852b74a5a5ea567fb7b3c504997e3c2edffb3bbd05c547fe74 (3,426,520 bytes), includes all executed sources, original parent and generated KMBs, exact receipts, original license and manifest. No private table or binary committed. Run from extracted root with Python 3 + NumPy:

    python quadratic_screen.py parent quad_receipt.json --banks 2 4 6 8 12
    python cache_shear.py parent shear_candidate --banks 2 4 6 8 12 --max-drop 2 --extra 32
    python project_tail.py parent projection_candidate --banks 2 4 6 8 12
    python dag_flip.py parent flip_candidate --banks 2 --steps 400
    python odc_eliminate.py parent odc_candidate --banks 2 4 6 8 12
    python row_joint.py parent row_all --banks 2 3 4 6 8 9 10 12 13 14 --extra 8
    python row_relaxed.py parent row_relaxed_receipt.json --banks 2 4 6 8 12 --extra 16
    for k in 2 3 4 6 8 12; do python localized_rebuild.py parent rebuilt_bank${k} --banks "$k"; done
    python combine_and_verify.py parent replay_combined

Use separate output dirs. Compare receipts and hashes; wall times may differ. The full reproduction sources are in the ZIP; the new two-sided relaxation source is also checked in here.

## References consulted

- Meuli, Soeken, De Micheli (2022), *Xor-And-Inverter Graphs for Quantum Compilation*, https://doi.org/10.1038/s41534-021-00514-y — optimize AND count and reversible pebbling under width constraints.
- Gidney (2018), *Halving the cost of quantum addition*, https://doi.org/10.22331/q-2018-06-18-74 — retain controls through measurement uncomputation and repay phase.
- Boyar, Find (2018), *Multiplicative complexity of vector valued Boolean functions*, https://doi.org/10.1016/j.tcs.2018.02.023 — jointly synthesize the full vector rather than each output.
- Mishchenko et al. (2006), *Using Simulation and Satisfiability to Compute Flexibilities in Boolean Networks*, https://people.eecs.berkeley.edu/~alanmi/publications/2005/tcad05_s%26s.pdf — exact observable care and resubstitution.
- Mishchenko et al. (2009), *Scalable Don't Care Based Logic Optimization and Resynthesis*, https://doi.org/10.1145/1508128.1508152 — wide-window synthesis with complete don't cares and interpolation.

Next non-duplicate direction: SAT/CEGIS with free three-bit row code per high address and output-direction changes in the outside-row kernel, jointly allowing cache and tail generator changes. Do not rerun fixed-code one/two-sided scans unchanged. Require exact arbitrary-target contract and complete official replay before claiming success. 3260 remains unmet. Lean local Boolean laws and cost inequality only, not formalized numeric ranks or complete KMB semantics.

Attribution: original builder Syed Asad Ali (Apache-2.0); chemistry lineage maoxin123 / Team ThemBones and goodpjw2008; V112, #181/#306/#401–409/#413/#416. Keep upstream notices.
