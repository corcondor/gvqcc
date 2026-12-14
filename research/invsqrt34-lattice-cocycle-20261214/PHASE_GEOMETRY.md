# Arithmetic-independent phase geometry (2026-12-14 JST)

Research scope: test the possibility that 36Q is genuinely cost-optimal, rather than assume 34Q must exist. This is a gate-model/target lower bound, not a KMB candidate or a proof of 36Q optimality. Validity means all legal inputs and all measurement histories; the finite official sampled tests alone do not imply that premise. Reference verifier pinned in ../invsqrt36-encoded-regions-20261213/next/base/verify_submission_invsqrt.py.

## Universal objective

Let F(Q) be the infimum of mean paid + synthesized T/4 over valid Q-qubit circuits. The criterion for 36Q optimality is F(Q) >= 36 F(36)/Q for every Q >= 22. The current 36Q incumbent gives an upper bound on F(36), not its exact value. If an incumbent has equivalent cost c*, proving F(Q) >= 36 c*/Q for every Q proves global optimality of that incumbent. Paid-nonincreasing 34Q is stricter than cost-nonincreasing 34Q. Wider architectures must also be considered.

## Rotation packing theorem

Fix a random-bit history. For KickMix operations other than generic Z_POW, phase is a multiple of 1/8 turns (or data-only); HMR/R random signs disappear modulo 1/8. Classical control is determined by the random history, not input. Thus the phase modulo 1/8 is a subset sum of R fixed angles, with one Boolean predicate per executed generic rotation, even if the arithmetic is arbitrary.

For x=65,...,3133452 the permitted phase intervals are disjoint in that circle. Indeed the relative gap between neighboring targets divided by their sum is 1/(sqrt(x)+sqrt(x+1))^2 > 1/(4*3133452) > 2^-24. The tick rounding margin is negligible compared with the strict gap. So R>=22.

For R=22, restrict to x=1036300,...,3133452: there are 2^21+1 distinct required codewords in a phase interval of width <0.000418 turns (including tolerance and rounding). More than half the binary cube is occupied. In each coordinate direction two selected codewords must differ only in that coordinate, hence each rotation angle has circular distance from zero <=0.000418 modulo 1/8. Then all subset sums are within 22*0.000418 <0.0092 of any one selected subset sum. But x=256 requires phase 1/16, whose distance from this tail interval exceeds 0.0615. Contradiction. Thus R>=23 per fixed history. This uses no chosen arithmetic or width.

## Boolean interaction / Walsh support theorem

On a fixed history, let P_d count executed CCX and CSWAP (CCZ contributes phase only and vanishes modulo 1/8). Each bit is initially affine in the input. After P_d data nonlinear gates every bit is of the form l(x) XOR h(Ux), where l is affine and U is a common collection of at most 2 P_d linear forms. This follows inductively by adjoining the two affine factors of each new AND. CSWAP uses the one product control*(left XOR right), then toggles both targets. X/CX/SWAP and resets preserve the class. Earlier rotation predicates remain in the class with the final enlarged U.

For any Boolean predicate g=l XOR h(Ux), the nonconstant Walsh support of g is contained in the affine coset l+rowspan(U), because (-1)^g is a character times a function of Ux. Each generic angle therefore contributes to at most 4^P_d nonzero Walsh frequencies. Working modulo 1/8 removes all other phases and any per-input integer turn ambiguity.

Compute the unnormalized Walsh sums of target ticks on x=1,...,2^21-1, setting the unknown, unconstrained x=0 to zero. Let E be the summed tick tolerances including 1 tick per cube point. A frequency with no generic contribution must have its target Walsh sum within E of the common negative phase at x=0 modulo 2^61; that unknown constant shifts every nonzero Walsh frequency by the same amount. Therefore all absent frequencies must lie within one circular arc of length 2E.

Exact integer FWHT and a circular sliding-window count (phase_spectrum_bound.py):
- 2^21-1=2,097,151 nonzero frequency indices
- E=3,182,919,780,924,121 ticks
- maximum number in any arc of length 2E: 69,331
- at least S=2,027,820 distinct frequencies require a generic rotation contribution.

Necessary inequality per fixed history:
    R * 4^P_d >= 2,027,820.
In particular R<=33 implies P_d>=8; P_d=0 requires R>=2,027,820. The exact full odd 20-bit affine cube independently certifies 1,048,319 required frequencies. These are spectral obstructions for the target, not lower bounds on the cost of a particular isqrt algorithm. The bounds are very far below ~1400 paid and say nothing by themselves about 36Q versus 34Q.

## Width-sensitive extension (open)

Represent the instantaneous bit state on the entire input domain by V=span_F2(1,q_1,...,q_Q), dim V<=Q+1. Free affine changes preserve V. A CCX replaces one coordinate w by w+uv with physical controls in the other-coordinate span; HMR removes a coordinate and adds a measurement-conditioned phase of m*w/2 turns; CCZ contributes a cubic phase; generic rotations contribute angle*w. CSWAP is a rank-one product update. Include the phase function, classical history, physical control distinctness and final restoration. This removes fixed isqrt, digit, carry and adder structure from the optimization model. A width-dependent lower-bound potential on this transition system, not a cut rank of a chosen arithmetic tape, is the missing ingredient. One can search for a potential whose expected increase under each allowed transition is bounded by its resource cost, and whose terminal value is forced by the target. No such strong potential is demonstrated here.

No main merge, no submission, no new paid or width improvement.
