# Two-row observer-span scheduling, 2026-12-13 — NOT ADOPTED

Pinned owner-provided parent aac3cb2d1db273279a6e3478812b65b3333e8028f604414745c81d5581c7715f, 36Q, 33 rotations, 1421.4375 expected paid. Original builder Syed Asad Ali (Apache-2.0); retain NOTICE/LICENSE. No circuit binary republished.

Selected current native interval [17031,17402): 19 CCX, seven conditional CCZ (3.5 expected paid), 17 private HMR, 15 external phase coefficients. The larger mapped [17031,17726) contains 11 CCZ (5.5 expected); two further CCZ at 17015/17030 precede this interval. Five zero wires at 17031; three at 17086/17102. Do not conflate these boundaries.

The new executable two_stage_dag.py extracts the SSA coefficient space and computes projected required-observer spans. Requires the pinned KMB next to repro.py. Sample 12,258 inputs; 51 independent directions including constant, 31 input directions, 19 products. Maximum projected required rank 33 including constant, and clean-product relaxed peak 34. This is not a physical scheduling certificate.

## Actual experimental receipts
The accompanying chat research ZIP contains the complete new forward/reverse, nonlinear-factor, same-scale quotient, C++ elimination, join and full-domain audit code and logs. This commit contains the SSA extraction and this summary, not the entire archive.

- Joint forward search: 6,792 states generated at product 19, 120 retained by beam, all have four unremoved directions beyond the exit span. No completed candidate.
- First row: 43,794 terminal affine spaces within one-CCZ budget; 45,798 superspace matches to 15 reverse target states, zero exact joins. First 3,000 superspace matches screened with joint future phase dictionary; 37,681 hyperplane tests, zero valid joins.
- Terminal same-scale quotient: 649 distinct debt classes, 39,164 free suffix columns with sampled rank 4,645; no member. 32,590 selected cubic columns; no one-cubic match.
- Modified second-row trajectory plus suffix: 15 dictionaries with sampled ranks 4,949–5,073. All 3,000 checked joins require residual rank 2 or 3; no rank-one case.
- Reverse alternative-factor synthesis with unrestricted second affine factor: 9,264 first-factor trials and 722 same-scale lift queries, no witness. Original product directions remain fixed in this model; arbitrary new arithmetic is not excluded.
- Budget 7 reference schedule: full-domain 3,133,452 inputs, structural width <=36, 19 CCX, seven conditional CCZ, 17 HMR, all entrance/exit data and local measured phase identities verified, 15 external phase coefficients. Same 22.5 expected paid as parent interval. Abstract schedule only; no physical KMB generated, no official verifier run.

No one-paid gain, no competitive candidate, no score update, no adoption/submission/merge. No expansion into stages 3/4 or Horner. Prior #688, #689, #687, #640, #612, #616 and observer-gauge/joint6 findings taken into account. Search bounds and sample rejection are model-specific, not a global lower bound.
