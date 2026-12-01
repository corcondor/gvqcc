# q36c 900Q guarded measurement adjoint audit

Research only. The reference KMB has SHA-256
`3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f`.

- [#541 scan](https://github.com/corcondor/gvqcc/actions/runs/46728365329/job/142932552882), head `bd80b422dc1a1204e93f11cc8272a06ff064ac48`:
  865/24,576 raw phase mismatches, zero quantum-value and external-classical
  mismatches, and an inconsistent 16,384-row training system (11,538
  columns, rank 4,418). One mismatch occurred in a 1,024-shot
  official-distribution batch in the diagnostic with the target coin forced.
  The uploaded artifact contains aggregate logs, with no individual witness
  or repair plan. Reject the #533 rewrite.
- [#553 coupled replay](https://github.com/corcondor/gvqcc/actions/runs/46736512480/job/142961746065):
  KMB SHA-256 `54df141d86e99aecea92bf52cf263a67c39265f2efddc8e01a27167624ca4a31`,
  900 qubits, 132,046,038 instructions, 51 fewer HMRs, no mean paid
  reduction in either 4,096-shot panel, and zero raw mismatches in both.
- [#545](https://github.com/corcondor/gvqcc/pull/545),
  [#549](https://github.com/corcondor/gvqcc/pull/549), and
  [#552](https://github.com/corcondor/gvqcc/pull/552) recorded zero paid
  improvement in their diagnostic receipts.
- [#555](https://github.com/corcondor/gvqcc/pull/555) already implements
  moving an existing HMR across a target-only XOR interval.

## Affine fanout and intervening phase

For a nonlinear update with value `f = g ∧ a ∧ b`, transport its
effect as an affine difference vector over the interval. Where a quadratic
phase touches two wires with values `u, v` and difference coefficients
`s, t`, the omitted update contributes
`f ∧ ((s ∧ v) XOR (t ∧ u) XOR (s ∧ t))`.
Retain the original classical guard versions. The quadratic contribution can
be cubic in live quantum values and is part of the cost of the rewrite.
A surviving output component or an intervening reset that observes the
difference requires a separate equivalence argument.

For a compiler experiment, slice backwards from the intended HMR, intervening
diagonal phases, and live outputs. Carry both the base value and the difference
to each observation. Compare the full guarded residual against allowed phase
operations and charge their actual paid costs. A SAT miter should return a
witness for any surviving phase, value or classical difference. An unsatisfiable
miter is only meaningful when the slice models every relevant write and
measurement-history variable. This branch has no full-tape pass or KMB.

The local Boolean theorems were executed with Lean 4.35.0 and reported no
axiom dependencies. Reproduce from the repository root with

```sh
lean +leanprover/lean4:v4.35.0 research/q36c_guarded_adjoint/GuardedMeasurementAdjoint.lean
```

The underlying approaches are described by
[Amy and Lunderville](https://arxiv.org/abs/2410.23493) and
[Yang and Yuan](https://arxiv.org/abs/2611.02345).
