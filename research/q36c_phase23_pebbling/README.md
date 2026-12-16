# Exact 900Q phase pebbling

Research only; original Apache-2.0 donor and NOTICE retained. Parent SHA256 3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f. Candidate SHA256 be79eb8857babf069b465274271ff4e903feb8ba45c64947751f7da1871dc396.

Full circuit scan: 4030 contiguous phase/conjunction intervals containing CCZ, HMR and at least two paid gates. 4026 have 11 paid gates (13-literal direct phase chain); four have 26, 36, 37, 37. The three phase-only large regions have 6 clean ancillas certified by conservative full-tape path-local constant propagation. At [115938925,115939175), enclosing guard is the unconditioned HMR result b49185 written at operation 115926089. Old private coins b51113 and b49699 are definitely overwritten before any subsequent read (ops 115939175 and 116211333). Replace the original 250 instructions by 192, with exact signed-monomial phase cancellation for arbitrary initial input values and every local measurement outcome. The other two 24-literal regions remain unchanged. No true weight supplied to the circuit; no postselection.

Local symbolic certificate: both regions implement the same negative-literal conjunction phase of degree 23, return all quantum wires unchanged, and use 6 clean scratch lines. Conditional mean paid 28.5 -> 28.0; HMR 31 -> 29; enclosing fair HMR guard means exact full expectation delta -0.25 paid. Static CCX 312246 -> 312244, CCZ 6716 -> 6717, HMR 80632 -> 80630. Q=900, ops 132046043 -> 132045985. Fresh classical bits 691866 and 691867 are private. No change to the other 17 submission members.

Independent complete-tape coupled replays:
- 2048 mixed weights, seed 726099, total paid 647376972 -> 647376270 (-702), zero raw quantum/phase/external classical differences.
- 2048 dense weight-35, seed 803741, total paid 647433922 -> 647433310 (-612), zero raw quantum/phase/external classical differences.
These are independent simulation diagnostics, not official verification or evidence of absolute decoder correctness. Existing low-weight decoder defects are preserved; the local diagnostic's absolute phase oracle is not certified against native KickMix.

Mathematical schedule uses Dijkstra on subsets of available prefix conjunctions with recursive measurement-debt costs; optimality only within that model. It does not establish a general lower bound. The 297-CCX forward prefixes at three large zero tests each consist of 3 successive 99-product layers; each has 24-dimensional left/right control spaces and rank-24 output, and the last two have combined control and output ranks 48. Simple shared-operand folding therefore does not justify deleting either layer. The #533 phase-residual candidate remains a separate research problem.

CI runs the exact public donor reconstruction, symbolic old/new local phase check, candidate SHA validation, local Lean identities, and KickMix 1.0.0 matched-input diagnostic. HMR streams differ, so uncoupled native paid differences are sampling noise rather than an exact expected-cost delta. No score, merge, submission or adoption claim.
