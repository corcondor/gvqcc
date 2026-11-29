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

## Paired-mask native result

On the same 64 weight-17 syndromes, two independent common-seed
comparisons yielded 64/64 value failures with the ordinary random E but
0/64 with all-zero E. The final syndrome hash is stable across the two
seeds for each E. Dirty ancillary and E-register mismatches are zero.
Final wrong phase is 25 and 32 under random E, and zero in both zero-E
runs. This rules out an E-independent value failure on these 64 inputs.
It does not establish that decoder arithmetic is correct under arbitrary
E or localize a particular quantum gate. Quantum states are equal at the
sampled 776,563,051 boundary but differ in all lanes by 799,029,284.
Late guard cut 867,974,972 through output does not reduce those counts.
See paired_mask.json; every comparison is on the unchanged circuit.
