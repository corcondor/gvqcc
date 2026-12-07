# General-input boundary formalization (#647 / #655)

Research-only, not a replacement DQI circuit. No score, adoption, merge or submission.

## Source anchors

* #647: 483a4f0d1ee9656d827342ffab876aaf0897f362, research/dqi_641_syndrome_checkpoint/{README.md,receipt.json,rootless_audit.py,Local.lean}. The 31 coefficients and modulus 0x1053 are copied verbatim. Its physical gauge/filter equivalence was reported in the original audit, not re-proved here (external chart and 360 individual witness files are not in the PR).
* #646: e64e2da2829590a46f6e0fdf917fb3fc3c1f32be. Rank audit is for the recorded dictionary, not a nonlinear impossibility proof.
* #655: e56029ffbfd56d24cd727bd56c76089d41415082, research/dqi_half_forney_integrated/{solve.py,integrated.cpp,reference_solve.py,receipt.json,Proof.lean}. The profile initialization is identical to integrated.cpp: A and B are the coefficientwise inverse-Frobenius even/odd halves, set a=A mod B and record the degrees of a in the Euclidean loop. The reported 300717 paid / 900Q is a fixed-profile stage, not raw-S DQI.

## New formal claims

### 1. Concrete quotient-only collision

Use the raw-S convention S_i = XOR_{(x,e)} e*x^(i+1) for i=0..69. A monic degree-30 filter G produces d_i = XOR_{k=0..30} G_k*S_(i+k), i=0..39. Arithmetic is GF4096 in polynomial basis, reduction polynomial 0x1053. All numbers in the certificates are 12-bit words.

Construct a nonzero vector in the filter kernel from initial words (1,0,...,0) by the monic recurrence. Independently solve the 70x70 weighted Vandermonde at the distinct nonzero nodes 1..70, split the resulting nonzero coefficients into two legal weight-35 patterns. Proof.lean recomputes the two syndromes and filtered words, checks legal support, equality of the two quotient vectors and inequality of the raw vectors. The first raw word is 391 vs 390, and both quotient vectors start with 2562.

Consequently no single function (linear OR nonlinear) from this 40-word quotient alone restores all legal raw syndrome vectors. This does NOT rule out arbitrary nonlinear encodings, a different state with retained information, coherent checkpoint generation, a supplied known cover, or streaming reconstruction with side information. It is an algebraic counterexample in the modeled syndrome ABI, not a proof of physical gate semantics of #647.

fixed_linear_obstruction is a separate abstract implication: if every k is the XOR of two legal encoded inputs (split_cover) and the fixed linear projection has a nonzero kernel, a left inverse on the legal set cannot exist. The Vandermonde surjectivity and dimension-to-kernel hypotheses for arbitrary physical projections are explicit assumptions, NOT a Lean proof of all 360 original per-bit certificates.

### 2. Exact legal weight-35 fixed-profile counterexample

35 divides 4095. Use the 35 distinct nonzero GF4096 roots of X^35+1 listed in Proof.lean, all with unit error amplitudes. The polynomial is a product of the 35 listed linear factors; the roots are simple, and the numerator from the unit-amplitude geometric quotients is P'=X^34. Thus the example requires no padding and is admissible to a general locator interface. The half split gives A=1, B=X^17. A mod B=1, B mod 1=0, so the Euclidean degree profile is [0], not [16,...,0]. The executable profile and certificates are checked in Lean. This disproves general coverage of the fixed-profile *domain*, not necessarily numerical failure of every possible extension or off-domain behavior of the existing tape.

### 3. Composition obligation

compose_total_charts proves a conditional raw-state/phase composition theorem: every legal input must be routed to a valid chart, the local stage must restore the intermediate state and implement the target phase, and the prefix must have a left inverse. It does not certify a coherent selector, measurement histories, work-wire cleanup, or gate costs. A physical implementation needs those obligations, raw-S to P,N conversion, dynamic degree-drop handling or a verified total schedule, phase and scratch restoration, width and measured paid, then Native KickMix and official evaluation.

## Verification

Run `lean -DwarningAsError=true research/dqi_general_interface/Proof.lean` with Lean 4.35.0. The CI workflow rejects sorryAx and Lean.ofReduceBool and checks the 12 printed axiom reports. No native_decide, sorry, or custom axioms. Concrete values independently recomputed before upload; Lean compiler status is determined only by the actual workflow logs. No local Lean toolchain was available at upload time.

Preserve prior attribution and Apache-2.0 notices; original DQI builder Syed Asad Ali.
