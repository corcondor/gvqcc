# Chemistry pure-address DAG, 2026-12-01 JST

**Research / rejected. No submission, adoption or main merge.** The parent is the 3262.0 CCX, 128Q family (302078 instructions), NPZ SHA256 dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. This redesign explicitly generates the five address tags for each of 14 subsequent banks and computes the XOR delta in 35 arbitrary independent target bits. No target-dependent nonlinear control. It extracts a pure-address product dictionary, prunes by output dependency, schedules products on demand and clears each cache by HMR and conditional CZ with the original factors live.

Actual serialized family: 3332 CCX, 0 CCZ, 675034 instructions, maximum 192Q. All 15 banks, all 1219 legal addresses, symbolic affine 35-bit arbitrary-target audit: zero state/phase mismatches; 1921144 HMR coefficient/address checks. 50 scheduling trials per bank, 750 total. No dependency-cone product deletion. Equal-use signature pairs 0; polar-factor groups 194, rank insertions 1022, no dependent group. Restricted negative result, not an unrestricted lower bound. Wider than previous 3332/133Q universal wrapper; 3260 and 128Q goals NOT achieved.

| Bank | Parent CCX | New CCX | Q | Ops |
|---:|---:|---:|---:|---:|
|0|241|241|192|74421|
|1|230|235|186|70698|
|2|213|218|133|32083|
|3|212|217|133|32479|
|4|213|218|133|32703|
|5|230|235|186|70956|
|6|213|218|133|31622|
|7|230|235|186|69926|
|8|205|210|133|31167|
|9|212|217|133|32367|
|10|212|217|133|32400|
|11|230|235|186|70834|
|12|209|214|133|31877|
|13|206|211|133|31287|
|14|206|211|133|30214|

## DQI discussion / strict budget
Respect AGENTS.md: only develop the 316k complete lineage. Existing root-known moment donor costs 207340 paid at 896Q. Front-end AND its inverse plus seam costs must total strictly less than 108660 average paid to reach <316000; a deterministic integer budget is 108659. Latest accessible root-free magnitude-polynomial donor: 93966 x 2 + 45045 = 232977; remaining strict budget <83023. Archived 894Q raw-S examples at 255777/260301/276057/307845 paid only handle fixed weight-35 Padé profiles. They are not a complete all-legal-input solution and are not proposed as a replacement lineage. No new DQI whole-circuit experiment in this PR.

## Reproduce
Python3 + NumPy; provide original pinned parent KMB/NPZ and the attributed codecs gvqcc_e0_e1.py, independent_full.py from the owner-only source bundle. Run redesign.py parent candidate --trials 50, then verify.py candidate. The full local archive GVQCC_PureAddress_DAG_3332_Research.zip SHA256 3246341ae0d3e7890e9acaedd95118f2a21d74f9c4029676f5b6812a7b41c968 contains source, original codec/license/NOTICE, generated KMB, and build/verification/rank receipts. No private tables or binary circuits committed here. Local Lean and KickMix unavailable (DNS failure). Strict Lean 4.35.0 CI checks local laws and budget arithmetic, not whole-circuit correctness. No official score claim.

Original circuit builder Syed Asad Ali (Apache-2.0); chemistry lineage maoxin123 / Team ThemBones and goodpjw2008; V112, #181/#306, #401–408. See the full bundled notices.
