# Temporal paid/depth co-design — research only
Extends #404 and reviews #405, #406, #407 and saved cross-session temporal synthesis. No new paid reduction, no official score, no submission. Use original 3262.0 128Q chemistry baseline, not rejected #405 high-cost candidate. The #404 corrected Lean CI passed (run 46434063293).

## Actual compiled variants
| Metric | Parent | No command growth | Depth priority |
|---|---:|---:|---:|
| Chemistry paid/pass |3262|3262|3262|
| Chemistry instructions |302078|302078|338301|
| Chemistry model depth sum |132300|109602|94338|
| InvSqrt static paid |1503|1503|1503|
| InvSqrt instructions |27362|27362|27916|
| InvSqrt model depth |16878|16088|15804|

Chemistry both variants: 36570 reachable address transitions, 3671628 exact phase-coefficient/address checks, no errors, 128Q. NPZ unchanged SHA256 dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. InvSqrt baseline SHA256 a545e8cf34f95cfbdaf0db475409e3a56dc4edefe3010cc5fa6cf4af89797e1a, 37Q. Both variants agree on 32768 paired input/history rows for all final wires, classical bits, relative sign, 55 rotation controls, 1503 paid guard masks, 1218 measurement inputs; all non-unconditional-CX instructions and metadata identical. Exact expected classical guard cost 11237/8. This is not official KickMix or an exhaustive InvSqrt proof.

## Model and identities
Arrival/deadline-aware commuting CNOT stars, with optional dirty-target balanced trees. Choose paid first, local estimated critical path next, then other tie breaks. Each accepted linear rewrite is independently checked as a linear map. General conjugate-injection identity and Boolean fanin/fanout laws in TemporalCost.lean. No new physical ancillas. Unit-delay all-to-all model with wire exclusivity, classical read/write dependencies and scope barriers; summed depths across banks are comparison proxies, not hardware timing or official reaction depth. Weighted sensitivity (paid/HMR/free delays 10/50/1): chemistry 210356 ->190580/174633. Paid-only depth sum 2606 ->2592/2594, HMR-only sum unchanged 1506; some individual banks worsen.

New paid search: full noncommuting Boolean composition on 8516 chemistry 2–4 CCX windows (2259 noncommuting) and 417 InvSqrt windows; 174 mixed CCX/CSWAP windows and three reduced-rank triples with affine-corrected two-product search; 472 two-cache-leaf liveness pairs, 3602 masked factor checks. No admissible new paid saving or width reduction. Restrictions remain; no universal lower bound.

## Reproducibility
Complete generated KMBs, original parents, compiler, independent validators, raw receipts, license/notices, Lean file in user research archive GVQCC_Temporal_Paid_Depth_Codesign_RESEARCH.zip SHA256 46aa8a314234d804fb4c91aeb947c67c334d2702bca8c5db5297dcef61aacc79. The archive is delivered in the conversation, not committed to GitHub. Scripts schedule_tree.py, finalize_time.py, verify_native_extended.py, inv_paired.py, guard_exact.py, nonlinear_windows.py, nonlinear_swap_windows.py, swap_care.py, swap_care_affine.py, leaf_schedule.py. See archive README_CODESIGN.md for reproduction.
InvSqrt no-growth SHA256 136fd38467720b685fab43871f3a6b2eafeefa93617c54e3bba39a0631fe377a; depth-priority SHA256 8b55a1d6e4b03a8054ef469c252569678741de5a3be06666f5bc3edc65c80522.
No main or submission changes. No DQI modifications. Do not count model time savings as paid savings or official score improvements.
