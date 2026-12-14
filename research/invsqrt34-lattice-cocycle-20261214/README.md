# 34Q research: staggered arithmetic lattice and phase coboundary (2026-12-14 JST)

Research only. Hard target: 34Q, expected paid no greater than current competitive 36Q, no increase in arbitrary rotations, exact restoration and valid phase. No new KMB or official score. Parent is the *older* early36.kmb at 6c870e02012b6e41e44fdfa7d2b4cdb974cd7194, SHA-256 49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2; preserve upstream NOTICE and LICENSE.txt. Indices below are zero-based native operations. The newer 59176 cost version has not been audited here.

## Difference from prior research

#477 nonlinear atlas blocked at 35Q; #612 word carry gauge preserved paid but remained 36Q; #161 two virtual-wire compilers failed; #687 global geometry proposed joint contracts without a competitive KMB. The new object is a staggered two-dimensional arithmetic lattice with a shared word and row sign, not independent word re-encoding or a fixed-boundary local rank screen. No claim of novelty in mathematical literature.

## Identities over GF(2)

For one adder row, u_i=a_i+c_i, v_i=b_i+c_i, hence c_(i+1)+c_i=u_i v_i, and c_i=c_n+sum_(j>=i) u_j v_j. The invertible in-place chart uses two CX and one CCX per cell, not an extra nonlinear product. All HMR signs sum_i m_i c_i pull back to (sum_i m_i)c_n+sum_j(sum_(i<=j)m_i)u_jv_j. This is a quadratic phase representation, not a complete physical HMR schedule.

For adjacent rows with the same a_i and b_(r,i)=s_(r-1,i-1)+beta_(r-1), define X_(r,i)=a_i+b_(r,i), Y_(r,i)=a_i+c_(r,i), L=X+Y, G=XY, and D_i=a_i+a_(i+1). Since s=a+L and c_next=a+G,

X_(r,i)=L_(r-1,i-1)+beta_(r-1)+D_(i-1),
Y_(r,i)=G_(r,i-1)+D_(i-1),
L_(r,i)=L_(r-1,i-1)+beta_(r-1)+G_(r,i-1).

In particular LG=0. The carry can be removed from the symbolic recurrence:

L_(r,i+1)=L_(r-1,i)+beta_(r-1)+(L_(r-1,i-1)+beta_(r-1)+D_(i-1))(1+L_(r,i)).

This is one product per cell. The physical old carry is affine on the staggered frontier:

c_(r,i)=a_(i-1)+L_(r,i)+L_(r-1,i-1)+beta_(r-1).

Thus if these values coexist on physical wires at HMR, the sign is recoverable with conditional Z only. This gives an exact coboundary on the diagonal adjacency graph; no nontrivial global homology or topological lower bound is claimed.

## Evidence

Run node research/invsqrt34-lattice-cocycle-20261214/audit.mjs . The body of the audit was executed on the GitHub-fetched bytes in a JS tool environment; the saved Node loader is not separately executed here.

57 chains, 375 full-adder motifs. On 8192 inputs with mixed fixed measurement history, 55 eligible chains, 364 cells (315 original HMR events) with exact local encoded/decoded data and sampled aggregate phase identity. One-row formal free-cube suffix propagation met degree >2 at all 57 chains, including two with dirty/nonchain targets assumed clean in the formal test; 52 of those chains had one quadratic product before the barrier. This rules out a simple fixed one-row chart, not the global problem.

Full domain, 3,133,452 inputs with all HMR outcomes set to zero (data predicates only):
- 24 aligned row pairs; one candidate [4601,4680] rejected.
- 145 shifted-cell relations, 454,350,540 cell-input instances: zero violations.
- 121 scalar recurrence relations, 379,147,692 instances: zero violations.
- 145 affine old-carry relations, 454,350,540 instances: zero violations.

Sampled five-cell blocks: 49 groups, support size 242–243 of 243 possible ternary words, all 49 difference sets full F2^10, so no affine projection 10 to 8 is injective on those sampled joint supports. For arbitrary ternary-pair cube {00,01,10}^5 this follows immediately because its difference set is the entire binary cube. Nonlinear information packing into 8 bits is possible in principle but costs and reversible implementation are unproven.

## Next implementation criterion

Construct a moving lattice frontier retaining the staggered L values rather than independently stored carries. At each step the one product must both update the next L and support erasure of the prior coordinates; include all row-sign computation, boundary columns, inverse arithmetic, generic rotation controls and actual HMR classical records. The new carry sign identity applies only while its source coordinates coexist, or if a correct phase-debt transport is realized. Do not count symbolic one-product recurrence as physical paid savings. Do not hide decoder costs or infer width reduction from ternary cardinality. Compare the fully serialized 34Q tape to the newest pinned 36Q baseline and verify all input and measurement-history contracts before adoption.

No main merge, no Kaggle submission, no native verifier claim.
