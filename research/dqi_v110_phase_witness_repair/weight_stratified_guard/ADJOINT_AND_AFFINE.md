# Native #385 adjoint and affine tests

Tape: exact post-DCE 900Q #385, SHA-256
9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9.
No emitted repair, paid change or official score.

## Adjoint row-space versus active quotient

Write S=Hx for the binary syndrome map and E for the classical query.
For test vector v, the exact phase for E=Hᵀv is v·S. Construct a
coordinate row of Hᵀ by taking the selected output bit after multiplying
a field basis bit by α^(k+1) in GF(4096). In the paired test u selects
one differing bit between input S and known corrupted output B. Thus
u·S and u·B differ by exactly one in every lane.

A quartet of nonzero pure row-space masks disabled b692730 on every
sampled lane, preserving S and producing exact phases. In particular
the guard is not [E != 0]. This only witnesses the tested row-space
masks; it is not a universal proof of the classical preprocessing.
The translated quartet uses the original ordinary mask E0 as a common
offset, querying E0+Hᵀv and three affine variants. The direct two-query
comparison should be interpreted only with the guard confirmed active
on both. Compare XOR and absolute phase; a common error is not repaired
by a successful XOR test.

## No fixed affine repair of the returned syndrome

Observe B_i=S_i+δ_i on legal w17 inputs. In these fixtures every δ_i
belongs to the dimension-48 binary recurrence space G, since the
frozen quartic is monic and determines the 66 later words from its
first four. The fixed-support four-point experiments have
S_a+S_b+S_c+S_d=0. If a fixed affine repair C(x)=A x+c would map all
recorded B_i to S_i, its linear part A would annihilate
δ_a+δ_b+δ_c+δ_d for each quartet. These witness sums span G
(rank 48 on the projection to the first four words). Hence A δ_i=0
for every recorded δ_i. The same conditions then require
A(S_i+S_0)=S_i+S_0, and those observed input differences have rank 840.
Thus A is the identity, a contradiction because it kills the nonzero
space G. This is a finite counterexample to one affine map on the
returned 840 syndrome bits. It does not exclude an adaptive repair
using retained quantum/measurement state or a different pre-return
operation. It is not a non-Clifford cost lower bound.

Separately, the small fixed rational charts tested over the 48-bit
seed (direct first four syndrome words, A mod K, A/R mod K, affine
A/R mod K, and its linear augmentation by R mod K) could not fit the
training data; 0/128 exact predictions on each held-out panel. The
same-locator four-point witnesses avoid confusing nonlinearity of
the syndrome corruption with an arbitrary affine intercept.

## Measured receipts

* Pure row-space quartet (64 identical legal w17 inputs, 2 coin seeds):
  guard false in every run; zero phase mismatches; returned syndrome
  SHA matches the exact zero-query baseline. These masks do not test
  the active arithmetic.
* Translated quartet: guard true in all 64 lanes of all eight runs.
  From cut 799,029,284 onward both pair differences agree with the
  original S in 64/64 lanes and with the corrupted B in 0/64 (per seed).
  All four variants have equal sampled qubit values, zero dirty
  ancillas and the same returned wrong B as the ordinary mask.
  The four absolute phase-error sets coincide, with 25 and 32 final
  errors on the two seeds. The four-phase XOR is zero on every tested
  lane. This rules out using the returned B as the row-space phase
  source for the tested changes; it does not certify other phase terms.
* Affine obstruction: all 1,152 active cases lie in the frozen
  recurrence chart. The 64 quartet residual sums span all 48 seed
  bits; original input differences span all 840 bits. This held also
  when the exact same public mask was used for all 1,152 inputs.
  Thus even choosing a fixed affine map for that mask cannot repair
  the syndrome from its 840 output bits alone.

For the next native change, target the return arithmetic and any
shared phase debt before state information is released. Do not add
the fixed-chart tail and call it a repair: the source of its 48 seed
bits is still missing from the native interface.
