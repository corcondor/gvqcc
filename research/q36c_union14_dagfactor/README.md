# Union14 DAGFactor (research only, 2026-12-04)

Based on the pinned RankBudget complete circuit. Extract the live Boolean XAG of all 4035 simplified predicates for the 7553 expected-cost groups. Stop linear-cone flattening at ANDs, public inputs, and multi-use roots. Cancel duplicate GF(2) atoms; perform four rounds of shared XOR pair extraction within an eight-atom sorted window, requiring support at least four for new pairs. Preserve original topology for unchanged cones. Rebuild complemented-edge XAG, use original last-use register allocation, and emit the cost accumulator. New plan is byte-checked against its actual original physical section at each of 14 charts, then spliced. The quantum tail remains unchanged.

The aggressive threshold-two variant compressed the graph but increased instructions (2226940 to 2330042 per objective). Threshold four reduces the actual emitted plan to 2167423. This demonstrates why graph size is not an adequate physical cost objective.

See receipt.json for measured full-circuit comparison. Lean certificates establish algebraic identities, not the entire extraction, graph optimizer or KMB compiler. No adoption or competition submission.

References: Boyar, Matthews, Peralta, On the Shortest Linear Straight-Line Program for Computing Linear Forms (2008), https://doi.org/10.1007/978-3-540-85238-4_13 ; Boyar and Peralta, A New Combinational Logic Minimization Technique (2010); PR #632, #633, #634. Preserve original Syed Asad Ali and upstream Apache-2.0 notices. Reproduction sources and full circuit in companion archive.
