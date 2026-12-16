# 889Q QV2 duplicate-assisted coherent release

Research only; no adoption, merge, or Kaggle submission.

Exact public parent SHA256: 3c03fa53dd86be8e2ea3caa5d37597d371bc49426605a57a6ae8d31adc3c2ef3
Intermediate (#536 debt-only) SHA256: 2bf7ae2908012d92bb0be51689dad7e824a4b54d37f9be9d47669c4432e5ddb8
Final full KMB SHA256: cdc0f165393ffd05ec920345c05e896c22e23b093b6fa58c509f7124b87307b8

| metric | exact parent | final |
|---|---:|---:|
| qubits | 889 | 889 |
| instructions | 58413215 | 58413239 |
| static paid | 333684 | 333673 |
| CCX | 324840 | 324830 |
| CCZ | 8004 | 8003 |
| HMR | 65337 | 65337 |
| mean executed paid (paired ordinary 2048) | 333238.68994140625 | 333228.17333984375 |
| mean executed paid (paired mixed 2048) | 333238.68994140625 | 333228.17333984375 |
| ordinary value errors | 0 | 0 |
| mixed value errors | 223 | 223 |
| paired raw output differences (each panel) | 0 | 0 |

Native KickMix 1.0.0 alternate local wheel. Matched inputs and simulator seeds; ordinary and mixed panels share the same seed schedule, so do not count them as fully independent. No official score or 102400-shot claim. Both panels had no phase errors on value-correct shots or public-mask errors. Inherited value failures remain; strict adoption not justified.

The independently regenerated cache pass scanned the complete 889Q tape. Nine clean-terminal repeats overlap the mechanism of concurrent #546; one additional repeat spans 115614 instructions (intermediate positions 11202972 and 11318586). Borrow host q888 while untouched; terminal target q882 has an exact live duplicate q877 immediately before terminal CCX. After updating q882 by the cached product, clear q888 by XOR of updated q882 and q877. This avoids the additional HMR of the earlier variant. Original HMR sequence and count unchanged. All forms are compared exactly; opaque symbolic abstractions are conservative. New extra duplicate read is checked not to intersect any other accepted host's borrowed interval.

Earlier all-HMR-release variant: 4096 ordinary shots, 333237.7155761719 -> 333227.5837402344 against #536 debt-only, zero paired mismatch; +10 HMR. Intermediate one-HMR variant: 2048 mixed shots, both 223 value errors, 110 raw output differences; rejected. Final duplicate-assisted variant has zero observed raw differences on both completed panels, but not a full proof of decoder correctness. Larger 4096-shot comparisons timed out and are not counted.

Other full-tape scans: affine-output measurement erase admitted zero; symbolic cubic debt transport admitted zero. GF(8) half-scale restricted-support search: for actual delta=5, both stages have affine dimension 10, target quotient rank 3, 43435 distinct nonzero quadratic-product classes, 43436 classes including zero (no zero-coset product). No one-coset solution. Not a general circuit lower bound.

#546: 324831 CCX, 8003 CCZ, 65337 HMR. #542 lower sampled paid but strict stress raw phase differences; not transferred. The 33 norm-closing replacements of #524 still violate the 889Q cap, per #544. Do not add any of these gains as if independent.

Reproduction sources, exact binary and receipts distributed separately. Original QV2 Matt Liston, Syed Asad Ali, Balram Srinivasan, Areeb Ali and contributors; preserve Apache-2.0 LICENSE/NOTICE. Local Lean identities are not a verification of the full tape or symbolic compiler.