# DQI D05–D07: joint norm/Schur/measurement quotient

Research only. No score increase and no paid-gate reduction claimed.

Baseline: Gray128-Reciprocal, 900 Q, 437614889 operations, 317994 static paid gates.
SHA256: `429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0`.

The 101+16*67 paid-product stages use shared 12-bit differences U=A+B and V=A+C.
The first stage's final quadratic row space contains the 24-dimensional pure-invariant
quadratic component of every later stage; this is not evidence that every component
is physically available at every intermediate time.

Within the common GF(4)-norm representation, the 67-term tensor splits into
17, 25, 25 norm terms. Eighty thousand projective line moves preserve the best
known count of 67. The 17-term kernel has target rank 12. The full GF(4) projective
dictionary has 1365 points, 1360 different nonzero quotient syndromes, five of
multiplicity two, and no zero syndrome. For quotient dimension <=3 the occupancy
bound excludes a <=16-term representation. In dimension 4 with <=1 doubled
syndrome, occupancy 16 would require all 15 nonzero syndromes, which contradicts
the maximum four line pairs at a doubled syndrome. For >=2 doubled syndromes,
9211247 basis candidates exhaust the case; maximum occupancy 13.
Run `python3 verify_norm_kernel.py --full`. This is a computational certificate
for this dictionary, NOT a general quantum-circuit lower bound.

Additional measurements:
* 25-term component: 5592405 GF(4) projective points, 25 inside the original span,
  each outside quotient class has one representative; no one-dimensional extension improvement.
* G17 binary polar dictionary: 2794155 planes; one-dimensional span extension,
  38971464 tested cases, best 17.
* Whole tape affine hull with correlated conditional branch joins: 317994 paid gates,
  190493 changed branch joins, 830 rebases, zero accepted removals.
* Whole tape common-factor cache: 540 known products, zero reusable target additions.
* CCX transport: 311200 scanned, zero fusion. CCZ transport: 6686 scanned, zero fusion.
* Sparse quadratic relation cache: timed out, no certified result.

The preceding round's physical candidate (900 Q, 437613541 operations,
317994 paid, SHA256 `aee95e75203d0ed2ba73382503794a4f376503fb87eb2a43f1a9acf0300e63c0`)
has 1348 fewer total operations, not fewer paid gates. The preceding paired C++
replay matched on 1312 shots, including 70 dense-panel union errors and 68
zero-panel phase errors already present in the parent. This round has not
generated a new candidate or rerun the official scorer or KickMix.

`JointNorm.lean` formalizes the local norm/polar/projective-line, shared-coordinate
and measured-XOR identities. Lean CI is required; the whole-circuit equivalence
and computational lower-bound certificate are not formalized by these theorems.
Do not merge or submit on the basis of this research.
