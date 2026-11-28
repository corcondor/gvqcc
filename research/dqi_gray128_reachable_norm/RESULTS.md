# Gray128 D01–D04: exact reachable norm certificates (research only)

Input: adopted Gray128 Reciprocal decompressed KMB SHA256
429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.
900Q, 437614889 instructions, 317994 static paid. Unchanged.

## Exact local certificates

| Site (all-quadratic atlas) | Physical instructions, inclusive zero-based | CCX | prior products | norm dimension |
|---|---|---:|---:|---:|
| 1401 | 416267452–416267918 | 42 | 56 | 6 |
| 1402 | 416268276–416268697 | 42 | 98 | 6 |
| 1946 (rank99 index 209) | 421362949–421367583 | 99 | 160 | 12 |

2584 sites audited: 2236 field42, 333 rank99, 15 rank15. All input
ranks remain 24/48/12 respectively. No sampled reachability assumption.
Local starting state uses conservative clean-wire facts from full tape.
All 24 quadratic identities independently verified by dense coefficient
comparison in the original local atom coordinates, using explicit
witness subsets of preceding product definitions. Whole-tape affine
snapshot replay gives exactly the same atlas. Treating all 900 local
entry wires as arbitrary does NOT certify these identities.

Write each local CCX definition as z_j + a_j b_j = 0. The exact certificate
for each quadratic form Q in operand coordinates and affine live repayment
L is the coefficient identity Q + L = sum_{j in J}(z_j + a_j b_j).
The full multiplication basis tables and irreducible field normalization
(0x1647 for degree12; 0x1b65163 for degree24) identify the relation spaces
with the Frobenius norm polar pencil, not merely with an empirical kernel.
Every nonzero alternating rank is 12/24; no rank-two relation.
For #325 this proves the local relation at rank99 site 209, not all other
65 sample-derived sites.

## New quotient synthesis

Each term has independent right-bank shear l_i(A) -> l_i(A)+s_i(B).
Solve exactly for all s_i so the added output polynomial lies in the
known norm pencil plus affine repayment. Kernel dimensions 84/84/198;
after removing own-right-factor square gauges, 42/42/99.
All 36 generated gauges passed exact equations. Searches:
- 1,200,000 site1401 quotient proposals: best42.
- 300,000 site1946 quotient proposals: best99.
- 600,000 proposals on exceptional 24-input/21-output dictionary
  (32 physical occurrences): best42.
No rank reduction.

## Observer scan

1863 compatible adjacent 42 pairs, 31 full shared banks (24 left, 7 right);
no exact same-factor reduction. 6 field42 sites output rank12->1 at next
nonlinear boundary; 4 field42 sites rank12->0. 15 rank15 sites rank10->6.
All lost directions are phase-sensitive, not accepted deletions.
Rank0 sites 2480,2575,2576,2577 affect 520,2002,1973,2078 CZ respectively,
each with exactly one product-dependent operand. The rank1 sites affect
42 CCZ plus 18 CZ each. HMR debt must be paid; no double-counting.

## Reproduction receipts

The source/receipt archive delivered in the conversation is
GVQCC_D01_D04_ReachableNorm_Proof.zip
SHA256 9fcfea979208c7d7c1a5c08004cf6c99c6da484286e6627773255d964010261f.
It contains the physical atlas, exact entry covectors, C++ extraction,
conservative local proof, dense witness verifier, normalized field check,
shear search, observer scan and logs.

- quotient/witness.cpp SHA256 fb216290ea9fe9741d073ada78f65c835021cb294f76a59269e69ae1eca38fc3
- quotient/witness160.rels SHA256 f92f5c8a03f753c908b7c982d8d88f9c514b79453bdbc849d310c7d1f88d2727
- quotient/certificates.json SHA256 34433b2f2542c92ebb9c4c9362384824742ac665028055fc5ac592f34f101746
- quotient/all160.tsv and affine160.tsv identical SHA256 08c647e5f9795a3b324cedc91882ca9e15c81f78c7a10c48fb7ca5d418b8d74c

No new full KMB, no paid or official score gain, no new Lean or SDK KickMix
pass (executables unavailable in local runtime). This PR is a research
receipt, not a competitive candidate. Preserve main and submission.
