# 3185 norm transport and joint 97-product audit

Research only. No submission, no adoption, no modified complete DQI. Pinned baseline DQI SHA256 1a854030307cec0b0df744ad4be285ca61dac6a7fb8ad0bdea4a8466d4f760c5 (900Q). Follow-up to #649, not another fixed-42 rank search.

## Actual circuit extraction
- 140 sites with 72+25 products; 122 recover a commutative associative GF(4096) multiplication isotope, 106 a homogeneous anisotropic quadratic norm q(x,y)=A*x^2+x*y+B*y^2, in two recovered field coordinate systems. Field order and nonzero inverses verified.
- On 104 of 106 norm sites the inverse is in the pure-function span after the following 25-product region (4096 inputs); in 65 sites both norm and inverse are in the span. This is not a free physical register allocation.
- 91 valid preceding-99-product candidates: 71 with no dependence on preceding product atoms and no opaque symbols in the relaxed affine propagation; 9 full product dependence; 11 with opaque symbols. 68 successive norm-site intervals audited: 21 with purely affine independent inputs; remaining 47 not resolved. Do not treat opaque symbols as proof of nonlinear independence.
- 169 70-product blocks; 148 commuting-product blocks with rank36 controls and rank24 outputs. Restricted cross-group pair/triple contraction admitted zero replacements. #499 rank62 tensor has different operand interface.

## Determinant transport
Let q'=C*x^2+x*y+E*y^2, x'=a*x+b*y+e, y'=c*x+d*y+f, with field-constant coefficients and D=ad+bc. In characteristic two,

q'(x',y') = D*q(x,y) + (q'(a,c)+D*A)*x^2 + (q'(b,d)+D*B)*y^2 + (af+ce)*x + (bf+de)*y + q'(e,f).

All terms on the RHS are binary affine in retained x,y,n=q(x,y). Therefore a dirty-target XOR of q'(x',y') is realizable using only X/CX, no nonlinear paid gates or ancilla beyond the input/output registers. The identity holds for arbitrary field coefficients, not just norm-preserving matrices.

Local construction: 106 actual extracted norm shapes, each paired with another shape in the same recovered field basis and a synthetic invertible coordinate transform with offset. 106 serialized 48Q component KMB files, 168..247 CX, 0 CCX/CCZ, 31906 exact degree<=2 coefficient checks, 13568 additional random dirty-target checks, zero mismatches. These transforms are constructed tests, NOT verified actual between-site transitions. Reader was independent of emitter's in-memory operation sequence, but not native KickMix. No free norm retention assumed. No whole-DQI replacement, no new paid gain or score.

## Cross-session and next admission
#524/#506 norm retention on different QV2 interface, #501 inverse component, #518 trace phase, #644 quotient and #648 dual-HMR are relevant but not additive savings. Latest cross-session 3185 score receipts identify different DQI SHA 99140910b2fad0acf54a4c79388bfd55e9ee6e8e2329c161b4311963d979220d, 315847.71309 / 315848.46681 mean paid in two official 102400-shot runs, both with zero observed errors. Not a result of this audit; inherited randomized predicate is not an exact deterministic correctness proof.

Admission: prove actual between-site relation and retained norm/operand access, fit 900Q, account for all old measurement outcome phase debts, then run paired full circuit comparison, Lean and native KickMix, official verifier. One eligible norm site could omit 42 products before retention/cleanup costs. No such site admitted yet. Keep prior best unchanged.
