# Projective locator/evaluator bridge (research, no splice)

This is an interface audit of the pinned post-DCE #385 900Q tape.
It does not emit a new full decoder, change an error count on submitted
circuits, or show a new score. The 316k lineage and zero/error cost gate
remain in effect.

Use syndrome series B=A/R+U/K over GF(4096) (0x1053). For the weight-17
recurrence of the previous receipt, K=1+120z²+480z⁴=(1+418z+836z²)².
For weight 15 multiply K by (1+3263z+2349z²)². Suppose a live pair
(Q,N) satisfies Q=D K with D a common-scale multiple of R, optionally
times additional split factors disjoint from R, and N≡QB (mod z^70),
with deg N<deg Q and the high-order coefficients compatible with that
key equation. Then U=(N mod K)/(D mod K). Reductions and division by
fixed K are binary-linear. The potential saving relative to BRIDGE.md
is skipping the 21-point middle product, but only when the correlated
pair is already live. At a simple physical root z₀, the common scalar
and K cancel in N(z₀)/Q'(z₀). Spurious distinct split roots contribute
zero. Projective.lean proves the conditional cancellation/uniqueness
steps, not the field implementation or native phase equivalence.

The direct word search compares each contiguous 12-bit word block to
R, A, Q or N across the same 128 fresh w17 lanes. It accepts an
arbitrary nonzero scaling for *each lane*, and tests both word and bit
orders. It does not search across disjoint or specially encoded
locations. A positive locator/evaluator pair also needs to be shown
to use the same scale and satisfy the joint key equation. No claim
about unobserved cuts follows from a negative result.

mask_seams.py scans both KMB classical columns for explicit public E
register uses. The large late region 799,029,285–808,534,361 (0-indexed)
is a useful phase-probe interval, not a formal proof of the internal
root scan. Compare the same syndrome and matched simulator seeds with
normal E and all-zero E. Zero-query phase must be zero at the return
boundary; nonzero is an independently witnessed error even without
decoding a mask. Paired relative phase is diagnostic, not a general
attribution to specific instructions unless the measurement and
temporaries at both boundaries are jointly understood.

For two common measurement seeds and the same 64 legal w17 syndromes,
uniform public E gives 64/64 syndrome failures; zero E gives 0/64.
Within each mask the entire syndrome hash is unchanged across both
coin seeds. Zero E disables the outer frozen condition on b692730 at
3,131,123 (normal E 64/64 true; zero E 0/64 true). Thus the zero mask
is a *bypass control*, not proof that in-branch value computation is
correct. The first persistent sampled quantum divergence in the narrow
window is between the cuts 776,565,900 and 776,566,000: 0→64 lanes and
0→11 affected quantum lines. The 100-gate slice has 36 CX and no
paid operation, and is under the long frozen scope. The activation is
data-dependent but by design; the value that fails to cancel on return,
not the existence of the branch, is the repair target.

The 260-cut scaled contiguous-word scan yielded no R, A, Q or N hit.
Its latest receipt is projective_fast.json. Neither the diagnostic
scan nor the positive arithmetic oracle authorizes a new splice.

## Nonzero branch control

Changing the query from random to one correct-aligned physical mask bit
keeps the outer guard true. The expected phase of the constructed one-bit
query is 1 in every lane (the support position and nonzero amplitude
come from an independent syndrome locator and Forney evaluation).
The two active-branch runs return the **same corrupted syndrome** in
64/64 cases, and their sampled quantum states agree. At the late mask-use
boundary 808,534,362 and at final output, their XOR phase agrees with
the independent expected XOR on all 64 lanes, even though each absolute
phase fails on 25 lanes at final output. This is evidence of common phase
debt and syndrome damage inside the enabled branch, not evidence that a
specific CNOT near the branch entry is wrong. It does not certify other
nonzero masks or clear the phase for submission.

A second measurement coin seed on the same inputs reproduces the
64/64 relative phase success after the 808,534,362 cut and at final
output. Absolute final phase misses are 25 and 32 under the two seeds,
matching lane-by-lane between the two active masks. Syndrome output
hashes match across all four active runs.

An independent follow-up probe may take a nonzero row-space mask
E=H^T l, so its expected phase is the directly known syndrome parity
l·S even when enabling the nonzero branch. This is the binary adjoint
of the syndrome map H, not a proposed fix or cheaper decoder by itself.
