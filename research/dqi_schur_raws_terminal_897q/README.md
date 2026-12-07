# Schur/Forney raw-S integration, 897Q — research only, NOT ADOPTED

Full native tape with raw S0..S69 input, E0..E4094 public masks, phase oracle and raw S restoration. Derived from experimental projective Thiele prefix and #655-derived persistent Schur/Forney stage, NOT the owner's 315072-paid DQI. All original attribution (Syed Asad Ali, upstream authors, Apache-2.0) must be retained. No JackVD generator used.

## Exact measured result
| Tape | Q | Paid | Ops | HMR | CCZ |
|---|---:|---:|---:|---:|---:|
| Projective Thiele experimental parent | 900 declared (896 used) | 742216 | 55871494 | 905632 | 0 |
| P,N stage, previous | 897 | 255815 | 28119232 | 80507 | 0 |
| P,N stage, blocked middle product | 897 | 203735 | 29711764 | 87251 | 0 |
| Raw-S integration | 897 | 625991 | 48448016 | 654347 | 0 |
| P,N stage, terminal determinant | 897 | 202043 | 29645180 | 85559 | 0 |
| Raw-S integration, terminal determinant | 897 | 624299 | 48381432 | 652655 | 0 |

624299 is 117917 below the separate high-cost experimental parent, **not** a new competitive improvement. New full-tape terminal improvement is 1692 paid and 1692 HMR at unchanged width. No conditional paid gates. Native KickMix 1.0.0, same 64 selected regular and 64 broad raw inputs, two seeds 37,217: initial integration regular phase error at lane58 for each seed; terminal version zero regular errors (128/128 executions). Broad phase errors 25/64 each seed, same indices on both integrations and parent. Every panel has zero raw S restoration, clean workspace, public-mask and private-bit errors. Native prefix readout: lane58 had 35 roots, reference phase correct, Schur chart rejected B(p)=0 at stage16; all 64 selected raw prefix references correct. Broad failures match reference from actual prefix. No general all-weight repair, official verification, new score, submission, adoption or merge.

## Method
At last Schur pivot, the remaining B is monic linear, A is linear. The scalar determinant is D=B(p) A_lead + A(p), valid also when B(p)=0. Avoid the redundant shear/division and directly scale two RHS by D^-1, with reversible measured cleanup and zero-totalization (zero is not a legal invertible pivot). Earlier scalar chart limitations remain. The input prefix generates weighted numerator e*x*G(x), G=product_{t=0..69}(X+t), and monic locator. Remap P_i to physical word 2i, N_i to 2i+1. Apply inverse xG(x) via exact dual public-mask controlled CZ expansion at nonzero nodes, no extra paid gates. At interpolation nodes, skipped mask terms are correct only on supported no-node-root chart. Prefix cut 9245732, inverse cut 46622967; exact macro cuts (reverse length differs from forward). 211128 paid each direction, 202043 for middle. Native Q header fixed to peak+1=897; no dummy gates.

## Reproduction
Full dependency source archive (companion handoff) GVQCC_Schur_rawS_897Q_sources_RESEARCH.zip SHA256 b4ebf1fe55225bba86afc4af7e413ae4acfd93635eaf267778ed68baf56ba548. Actual KMB companion GVQCC_Schur_rawS_897Q_624299_RESEARCH_KMB.zip SHA256 b2c8bc8595a0054b64cb1f84b6c03292c58f055b2a6d77dd458bb08efe27b2c9. Source archive contains prefix/{compile_projective.py,projective.py,quotient.py,reference.py,expand.cpp,fixtures.bin}, stage/{forney_full.py,forney_fast.py,field_reference.py,gate_library.py,rank42.py,schur.py,emit.py,forney_native.py}, integration and receipts. Archive not uploaded to GitHub; core new scripts and recorded hashes here, companion needed for exact upstream dependencies. Runtime not redistributed.
1. In prefix: python compile_projective.py --quotient; compile expand.cpp; ./expand program.bin projective_full_900q.kmb; assert SHA 21c0341ad693bf054089408682018dac04015e7be90d191aed789f3e10ba3a7b.
2. In integration: PYTHONPATH=../stage python terminal_pivot.py full; assert stage SHA db2076fd301dc6cf6396b4e5942017855052567f89416a0a135ef2360452a98d.
3. python splice.py ../prefix/projective_full_900q.kmb terminal_full.kmb raw_s_terminal.kmb; assert final SHA 30fbe71eb4fba6d28a2f2b82b6c9dc2fe299defcc176facf7d40646e0ae92ded.
4. python native_raw.py raw_s_terminal.kmb ../prefix/fixtures.bin, with pinned native module SHA d965e0ad42e7e3a147d4b28d6971a517f772dd79795cfc364be2fe9ffe3a7b80.
5. audit_seam.py captures actual prefix. Local algebra not whole-tape formal proof. Lean not executed. No competition submission.

Earlier references: #269 #284 #333 #508 #655 #661. Preserve original Apache-2.0 license and NOTICE. This is independent research; not a copy of the external JackVD 313k tape.