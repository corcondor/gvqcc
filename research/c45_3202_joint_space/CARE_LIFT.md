# C45 3202: factor-plane closure, care-lift, and dynamic high-space synthesis

## Baseline and scope

Pinned parent: commit `86c0abc609312096758b111f88ef4341ef098e4c`, PR #639.
Input: `research/c45_3215_to_3200/candidate.zip`, Git blob
`9297ba76e9c5312806ac3d2a4c853e0d5b23fb75` (1,670,621 bytes).
Keep the parent's 3,202 paid/pass, 128Q ANGLE and 405Q overall as the only
verified baseline. No replacement KMB, merge, competition submission or new
Lean, KickMix or official evaluation was performed.

Experiments below used the actual NPZ and/or KMB data obtained from the pinned
archive, with exact bit-parallel BigInt calculations. `care_lift.py` is a
reproduction port of the final fixed/dynamic generation experiments, not a
claim that this Python port has already been executed on the archive.

## 1. Restricted factor closure

* For ordinary banks, fix the current cache and terminal product space.
  Solve the full right-factor linear system for the sampled left factors:
  7,326 left factors, 725,274 multiplication-image columns, no new product
  combinations beyond the existing common-factor combinations.
* For each of five head banks, on the current three-bit split, examine the
  complete cared high columns and all 2,667 two-dimensional subspaces of the
  seven-dimensional low function space. The test is
  im(sum_i c_i M_i) subseteq P, equivalently q^T sum_i c_i M_i=0 for q in P^perp.
  13,335 plane tests; no new cross-plane combination. Nonzero solution
  planes for banks 0/1/5/7/11: 75/76/81/77/79. Existing products sharing a
  plane have independent output masks.
* This only constrains synthesis inside the existing terminal span and split
  model. Products outside that span, changed charts, and changed cache
  architectures are not excluded.

## 2. New scalar-cover comparisons

For five head banks, five charts per bank, enumerate output directions of
Hamming weight at most three in an independent output basis, greedily select
a minimum-weight basis of these candidates, complete the nested cared
columns, and reconstruct the pure corrections explicitly.

First group of charts: (4,5,6), (4,5,8), (0,1,2), one bank-specific 4-bit
split, and (0,1,2,3). 126,375 output-direction candidates; 944,725
reconstruction checks; zero discrepancies after correcting the initial
bank-0 32-bit-mask overflow and rerunning it with arbitrary-width masks.
For (0,1,2,3), the exact scalar construction uses 240 mixed products,
11 nonlinear low monomials and 69 nonlinear high monomials: 320 paid,
126Q by static resource accounting, not an emitted KMB. For (4,5,6)
the corresponding numbers are 120+4+151=275 paid, 201Q. Neither is adopted.

Second group: (8,9,10), (7,9,10), (6,9,10), (7,8,9,10), (6,8,9,10).
Another 126,375 output-direction candidates and 944,725 reconstruction
checks, zero discrepancies. The (8,9,10) chart is particularly interesting:
write a=256x+y, where x takes only 0,...,4, and x=4 permits only y<195.
The normalized low function space has dimension four, with indicator basis
ell_1,...,ell_4. On this care set, ell_3=a8*a9,
ell_1=a8+ell_3, ell_2=a9+ell_3 and ell_4=a10. Hence only one
nonlinear low seed is required.

| Bank | verified parent paid | mixed | low | corrected high demand rank | rank-budget (not paid) |
|---:|---:|---:|---:|---:|---:|
|0|243|60|1|155|216|
|1|235|60|1|150|211|
|5|234|60|1|150|211|
|7|235|60|1|150|211|
|11|234|60|1|150|211|
|sum|1181|300|5|755|1060|

The five rank-zero mixed directions in bank 0 are retained as pure
corrections. All 30 nonzero mixed directions have scalar mixed rank four.
The high-only free rank is 9 for bank 0 and 14 for the others, including
five invariant, high-only word tags. Mixed high rank is 120; pure
corrections raise the rank to 155/150. Generating the entire high monomial
basis would instead require 247 products and the static construction
would use 308 paid and 294Q. The smaller rank-budget is an optimistic
accounting quantity within the chosen architecture, not a physical circuit
cost or a global lower bound.

## 3. Deficit/overhead accounting and fixed completion

Let W include the free high space and all desired high functions, and V
be the span of generated functions. For the monotone independent-product
model define d(V)=dim(W+V)-dim V and e(V)=dim(W+V)-dim W.
An independent new product inside W+V reduces d by one; one outside W+V
increments e by one. At completion, paid=d(initial)+e, with recomputation
and physical placement excluded.

Bank 5 needs strictly fewer than 234 total paid. With 60 mixed products
and one low seed, high generation is limited to 172 paid, so a 150-rank
target permits at most 22 independent overhead directions.
Use the kernel of b -> ab mod (W+V) for each fixed a in a basis of V;
select overhead products by predicted quotient-kernel rank gain.
Three fixed-completion runs (seeds 1,17,12345) each generated 22 overhead
directions and zero target directions; 46,161 multiplication-image tests.

## 4. Dynamic care-lift (executed on bank 5)

Write the four mixed high functions for each independent output as
h1,h2,h3,h4. Pairing two split products gives the pure-high correction
q=D(0,y)+h1*h2+h3*h4. Freeze h1,h2,h3 but keep h4(y) on the 61 unused
cells as an unknown z_i(y), one for each of the 30 outputs. The completed
functions are h4^0+z and q^0+h3*z, with 1,830 free bits.

Let C be the restriction of the augmented target space to y=0,...,194.
Its rank is 164 including 14 free directions. Require every additional
overhead seed to be independent on this restriction; each p with
p|care in C has a unique coefficient vector. Substituting that vector
in the full-space target equation gives, at each missing y, a binary
linear equation in the 30 z_i(y). Retain a candidate product only when
all 61 equation systems remain consistent and p is independent of V
on the cared restriction. This couples basis generation and the choice
of previously unspecified values, rather than freezing a completion.

| Seed | Overhead | Target gain | Generated products | Remaining target deficit | Product image tests | Consistency tests | Independent completion equations |
|---:|---:|---:|---:|---:|---:|---:|---:|
|1|22|29|51|121|57538|30815|1752|
|17|22|29|51|121|60871|35785|1753|
|12345|22|29|51|121|57882|35043|1756|

Totals: 176,291 multiplication-image tests, 101,643 consistency tests.
For every run, the explicit completed high functions have target rank 164,
the augmented space has rank 186, generated span rank 65 (14 free + 51
independent products), and every generated product is independently
validated against preceding factors. Zero full-space membership
discrepancies, generation relation discrepancies or legal output
reconstruction discrepancies (36,570 output-bit checks per run).
No full target generator was completed. 29 directions are **not** a
29-paid reduction.

## 5. Extensions: symplectic pairing and redundant gauge

For the rank-four mixed slice, write the low and high factor vectors as
ell,h. Transform ell by S in GL(4,2) and h by S^(-T), preserving ell^T h.
The quadratic pure corrections are controlled, modulo linear terms,
by a nonsingular alternating form on four dimensions. There are
|GL(4,2)|/|Sp(4,2)|=20160/720=28 distinct such forms. Choose pairing and
output basis jointly with completion and synthesis, not independently
of the corrected high space.

For a fixed pair, P(h1,h2)=(ell1+h2)(ell2+h1). The identity
P(h1+z1,h2+z2)+P(z1,z2)+P(h1,h2)
=ell1*ell2+h1*z2+h2*z1
holds over the Boolean ring. Thus duplicating a low plane with an
extra mixed product introduces two arbitrary high gauge functions and
the high correction is affine in those functions; the z1*z2 term cancels.
For distinct low indicators the extra pure-low term is zero.
These gauge variables can be defined on all 256 high cells, not merely
the 61 unused ones. They are not free quantum wires: their generation,
rank, extra mixed product, lifetime and measurement debts must be charged.

The 29-direction plateau nearly consumes the available completion
equations (74--78 binary degrees of freedom remain across the 61 cells).
The next joint optimization should vary the 28 pairing forms, output
directions, and optional redundant gauges to maximize target-compatible
multiplication closure while charging overhead and every extra mixed
product. Only then attempt the width-82 workspace pebbling and HMR
phase-correct physical schedule. No claim of improvement until a new
128Q KMB passes independent replay, Lean, KickMix and the official verifier.

## Reproduction

Use the exact pinned archive; the port checks its Git blob hash.

    python research/c45_3202_joint_space/care_lift.py path/to/candidate.zip --bank 5 --budget 22 --seeds 1 17 12345 --mode both --cert-dir certificates

The optional certificates contain the generated Boolean truth tables,
their two factors, and the completed target functions. They are
algebraic partial-generator certificates only, not KMB files. The Python
port has not been executed on the real archive in this session. No
changes to the candidate ZIP or main branch.
