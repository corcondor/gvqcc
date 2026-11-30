# Balanced elliptic / GF(4096) triangular shear — 316k donor only

2026-11-30. Research component, NOT a complete decoder or a competition submission.
AGENTS.md requires the 316k lineage to remain the sole full-circuit development target.
UPA35 V12/V13 sources are used only to extract reusable mathematical components.

## Reproduction

Run `python3 verify.py` from this directory on little-endian Linux with g++.
It generates actual forward/inverse KMBs, checks the elliptic tensor on all 144 basis
pairs at generator startup and independently replays each KMB on 512 bit-sliced inputs.
No KickMix, Lean, official verification or full DQI score is claimed by this test.

## Exact fixed-profile contract

Two 35-word GF(4096) banks A and B (840 qubits), two clean parity ancillas (842 total).
For n<=35, preserve all A and update B_i to B_i + sum_{j<i} A_{i-j} B_j
for i<n, leaving i>=n untouched. A_0 is unused. B may initially be arbitrary.
This is an in-place unit lower-triangular polynomial multiplication, reversible
by reversing the gates. The fixed split processes the high diagonal block,
then adds the cross product using the still-unchanged low coefficients, then
processes the low diagonal block. Cross terms are disjoint from their targets.
Transposed Lagrange evaluation contracts the entire rectangular cross term using
n-1 field multiplications. The rank-42 genus-one tensor computes each product
and temporary evaluation basis changes are undone. There are no HMR gates.

## Local measured counts, not full DQI

| n | Schedule | CCX/paid | instructions |
|---:|---|---:|---:|
|17|plain|5712|87856|
|17|3-word blocked|2772|147166|
|17|balanced|2268|102330|
|35|plain|24990|384370|
|35|3-word blocked|10206|1191738|
|35|balanced|6174|485470|

All variants 842Q; CCZ, CSWAP, HMR zero. Balanced 35 saves 4032 paid and
706268 instructions versus 3-word blocked; it increases instructions versus plain.
The local C++ replay and a separately generated Python replay each exercised
12 circuits x 512 lanes = 6144 checks with zero discrepancies.
The balanced-35 forward KMB SHA256 is
`5b73f2f7f08b20a330f4a480cd5af4734db7e15d267a5861d2b73490431c3e4e`.

## Integration status and blockers

- Donor references: #303 adaptive half-GCD, #326 half-degree Bezout,
  #329 in-place Euclid reversal, #333 transposed return, #387 projected tensor,
  #392 complete 316k candidate.
- Fixed degree and two full live banks are assumed. The current generator does not
  implement coherent degree/valuation selection, variable offset routing,
  the two-input polynomial matrix recursion, or their adjoint.
- Before physical substitution into a pinned 316k KMB, prove the matched interval
  implements the above shear, has the required two scratch wires and leaves the
  same public-mask, phase, dirty-work, and restoration semantics. Count only
  physically replaced operations. No such full-circuit splice has yet been made.
- Do not substitute V13 or extrapolate the local reduction to the whole circuit.
- Preserve the current adopted artifact. Required completion: 316k lineage,
  <=900Q (aim 896/895), <=499M instructions, <316000 average executed paid,
  zero errors, native KickMix 1.0.0, strict Lean and official 102400 shots.

The core was slimmed from the V12/V13 research archive and independently
reproduced the exact balanced-35 KMB SHA256. Source attribution is in LICENSE
and NOTICE. The generator emits diagnostic circuits with S/E-shaped register
headers; they do not implement the competition syndrome decoder.
