# Fixed-annihilator bridge for legal low-weight DQI inputs

This is a diagnostic and a value-level construction, not a patched KMB.
Baseline is the SHA-pinned post-DCE #385. Do not substitute a model for
KickMix, or infer Kaggle score from a component.

## Exact algebra and a new short-prefix oracle

Use forward polynomials in F[X], where F is GF(4096) with modulus 0x1053.
Write B=S+δ, with S[j]=Σ a_i x_i^j for distinct nonzero x_i and a_i≠0.
For a fixed monic H with H(E)δ=0 and H(x_i)≠0,
H(E)B is a moment sequence with exactly the original support and amplitudes
a_i H(x_i). The w×w Hankel matrix of these filtered moments is
V diag(a_i H(x_i)) Vᵀ, with square invertible Vandermonde V. Therefore
the first 2w filtered samples give the unique monic characteristic
polynomial P=∏(X+x_i). A filtered sample needs h=deg H additional
words of B, so both observed interfaces w=17,h=4 and w=15,h=8 fit a
38-word prefix. This mode needs the weight/H model as an input assumption;
it is not a coherent or free branch detector. The complete 70-word check
in the reference rejects out-of-model continuations once P is recovered.

The weight-17 H is (X²+418X+836)²; the weight-15 H15 is the square
of (X²+418X+836)(X²+3263X+2349). All 4096 field elements were evaluated
against both quadratics. Hence neither factor erases a physical root.

## Conditional locator-live branch

If P and B[0:21] are already live, get four P(E)B residuals from
one length-21 cyclic middle product with primitive root 1315. Reverse P
and keep coefficient indices 17–20. Product exponents above 20 wrap
only to the discarded range 0–16. This replaces 72 generic products
by 21 plus fixed binary-linear maps (before native workspace costs).

Compute A=P⁻¹ mod G for G²=H using the nonzero quadratic extension norm.
Then J=A²P mod H: JP=(AP)²=1 mod H in characteristic two. The product
for J uses at most eight field multiplications. Extend the four residuals
to seven by H, then use J(E) via a length-7 cyclic middle product
(root 937, output slots 3–6). Extend the four seeds linearly to 70 and
XOR them into the corrupted result. The guard/support model and phase
contract are not implicit. The 36 forward products exclude inversion,
uncompute, additional storage, reset/measurement and phase repayment.
At the 42-CCX field multiplier of #387, those 36 forward products
alone price at 1512 CCX if appended as-is. This is not a lower bound or
a cost-neutral candidate. In a joint compiler, look for reused values
or replace an existing calculation; do not append this pipeline and
call it a reduction.

`python3 bridge.py` is a self-contained oracle test. `bridge_native.py`
reuses the existing streaming reader and official sampler. Intermediate
wire hits are only a sampled exact-signature test: absence excludes the
tested unencoded layouts at sampled cuts, not a scaled or encoded
representation, and not an entire execution interval.

## Full-tape receipt and next integration gate

Native replay of the SHA-pinned #385 on 384 fresh legal inputs: w15 and
w17 both had 128/128 value failures before repair and both had the
predeclared filter match on 128/128. The 38-word oracle recovered both
sets of true locators. For w17 the full recovered residual matched
all 8,960 words. Native w18 control was clean, and all panels had zero
dirty ancilla/mask mismatches. Raw wrong phases on already value-failing
lanes (52 for w15, 57 for w17) are not corrected by the classical oracle.

At 115 sampled cuts, the 252 final corrupted-prefix bits were all live
at the phase suffix, but not one nonconstant exact bit signature of
unencoded P or PH was observed at those cuts. This rejects a direct
late splice with those unencoded words. It does not reject a short-lived,
projective, reciprocal, or transformed representation. Locate a native
arithmetic boundary and test its projective convention before compiling
more nonlinear work.

The linear component was additionally tested on all 900 or 936 binary
basis vectors, respectively. The schedules are CNOT-only, so basis
agreement plus linearity certifies the whole value map for that local
interface. The history-bit phase of the full circuit is not part of
this component certificate.
