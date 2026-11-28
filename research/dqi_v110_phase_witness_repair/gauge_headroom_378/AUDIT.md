# Gray128 gauge headroom and zero-flag audit (research)

No scoring circuit was changed or submitted. Adopted donor SHA256:
`429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0`.

## Independent host bound for the #378 selector model

On the same 512 ordinary inputs, replay the hash-pinned adopted donor through
op 391392923, immediately before the original gauge entry, and capture all 4025
classical regular points, active scope, incumbent and the special-guard
affine leaves. Independently verify the GF4096 trace-dual map over all 4096
elements and 49,152 scalar-by-basis cases. Recompute #378's fixed orbit and
22 subfield anchors on those captured points. Then enumerate all nonzero
slopes and all intercepts. The special Boolean test is the 23-leaf, 11-AND
objective extracted by #375 on this adopted donor, not a guessed bonus.

- 512 active. The #378 model improves the incumbent by 227 regular hits.
- Exact unrestricted extra headroom: 480 regular hits; with the modeled
  special guard, 482 objective hits, or at most 5,302 paid (11 per hit).
- Assuming these same entry/guard semantics on #378 and no other cost changes,
  #378's reported 161,844,878 can at best reach 161,839,576, still 1,925 above
  adopted (161,837,651); the mean floor is 316,092.921875 on this panel.
- Even the relaxed bound of one favorable exceptional hit per lane gives at
  most 10,912 gates, too little to go below 316k on this panel. If a second
  unmodeled 11-weight predicate is allowed, the same conclusion about 316k
  still follows; not the stronger adopted-tie conclusion.

This is a conditional oracle bound on the specified seam and fixtures. It is
not native execution of a new selector, not a universal minimum, and not a
proof the unrestricted maximizing gauges preserve phase. The compact #378 KMB
was not independently replayed for this audit. Full-circuit changes elsewhere
can still change the cost. No per-lane captured data or maximizing parameters
are published.

## Existing q548 on the adopted tape

At op 420682099, X on q548 enters the reported interval. The value is stable
through just before HMR of q548 at op 422116711 in this test. Build 32 matched
pairs per seed: zero vs a legal weight-35 syndrome with exactly its first
34 moments zero, using the barycentric interpolation formula. Share public
masks and HMR coins within each pair. Four seeds = 256 executions, no flag
disagreement with the true zero predicate; 58 zero trajectories with odd
baseline phase had no false positive on their legal nonzero partners.
This supplements, not replaces, previous stratified checks. It is not a
universal q548 proof or a result on raw #378.

The late phase from this HMR to the final output is nontrivial on the zero
state: among four independent 64-lane zero batches, 29,40,38,29 lanes have
odd suffix phase. XORing only the q548 measurement coin leaves 32,31,24,32
odd residuals. Simply using q548 to apply the early shadow phase, or treating
its coin as the entire late phase, is therefore not a valid repair. No
drop-in zero-paid phase guard admitted.

## Reproduce

Use the #378 source archive's root (round3, round4, joint_next) and place
these C++ sources in round4. Supply the raw adopted KMB, #375 gauge/special_terms.txt
and the original #378 combined.bin; verify donor hash before running.
Build with `g++ -O3 -march=native`. Run
`gauge_capture_exact <raw> joint_next/combined.bin <special_terms.txt>`,
then `gauge_bound_exact round3/coeff.txt <capture.tsv> <special_terms.txt>`.
Run `leading_zero_probe <raw> unused <seed>` for 1234,3217,3997,551426.
For the zero-phase suffix use #378's own zero_phase_cut.cpp. No official score.
