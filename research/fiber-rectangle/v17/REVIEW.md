# Review map for Part XVII

The three manuscripts compile independently. Start with [core.pdf](core.pdf) for the observation problem, [cubes.pdf](cubes.pdf) for the higher-order analysis, or [elliptic.pdf](elliptic.pdf) for the complex curve example. This is a proposed framework and a set of review drafts, not an externally refereed classification of all invariant theories.

## What is standard, and what should be examined

- **Integer systems.** The short exact sequence is ordinary universal coefficients. Check the two operational consequences separately: feasibility uses Smith coordinates of `D` inside the *integral* kernel of `B`; extension uses the image of `B` inside the feature lattice. The count of extra scalar tests is for the separated two-stage model, uniformly in the label group. It is not a bound for tasks restricted to a fixed menu of small local probes. The compact abelian dual formulation uses closedness, not merely dense image.
- **Interaction hierarchies.** The underlying projections are the familiar anchored decomposition and orthogonal functional ANOVA. Distinguish reset at a point from conditional averaging. In the phase repair proof the anchor must be shared across all projections inside the product. Averaging the resulting error permits one deterministic choice of anchor; there is no global logarithm assumption.
- **Cubes.** The comparison is an exact normalization of the box and Gowers recursions by a Gram square trace. It is not an assertion that unrestricted Gowers cubes and coordinate boxes agree. The nilspace target is the standard abelian degree structure, not a classification of arbitrary cube spaces. For the arithmetic inversion, all precision levels use the same history. In the prime-power example retain the factor two in the determinant, the common-divisibility term at level zero and the distinction between the cube moment and its eighth root. The Laurent pole describes the large-precision asymptotic at fixed prime. The series calculation is independent of a global higher-order inverse theorem.
- **Elliptic curve.** The sigma identity, torus uniformization and the degree of the Weierstrass map are classical. Check the distinction between two experiments: a kernel of four point evaluations, and the parallel transport around four edges of a rectangle. For the inverse problem, the first dataset is the *whole function* of translated holonomies of a fixed shape, not one scalar. A periodic real lift exists for exact data produced in the model. The two generator phases are required in addition to curvature to identify a connection. The fixed-band optimization is for absolute errors in the lifted integral, in marked period coordinates, not errors after division by the area. The finite matrix obstruction concerns a scalar multiplicative commutator and does not certify a physical implementation of a line bundle.

## Reproduction

From `v17/`:

```sh
python3 -B hrit.py < example.json
make data
make papers
make lean
```

`make -j3 check` runs the three checks. Use Python 3.10+ with assertions on, pdfLaTeX with Latin Modern and TikZ, and Lean 4.19.0. The project in `../v4/lean` pins mathlib revision `c44e0c8ee63ca166450922a373c7409c5d26b00b`. On a fresh machine with elan, install the toolchain and run `lake exe cache get` from the Lean project before the build. Only the four Part XVII modules are required. `AuditXVII.lean` shows the assumptions of selected endpoints and the axiom dependencies of the public theorems. The formal scope is specified in each manuscript. The included audit is not a proof of claims outside that scope.

`hrit.py` accepts a positive site count, integral feature and test matrices, a modulus at least two, and optional readings. For no features use `B: []`; for no comparisons use an empty row for every site in `D`. Residue divisors refer to the unreduced integral system. `read_mod` specializes the residue to the given alphabet. A returned representative is one witness, not a canonical orbit representative. The dense Euclidean implementation is intended for small examples. `stress.py` checks feasibility against direct enumeration on small instances and compares the prime-power formula to independent truncated valuation sums. `verify.py` performs exact finite checks. `torus.py` uses ordinary floating point and explicit tolerances, not certified enclosures. Its elliptic density quadrature is separate from the inversion experiment on a prescribed trigonometric polynomial.
