# Integrated #550 / #548 exact 889Q research circuit
Reapplied #548's actual affine retirement compiler to the complete #550 candidate; did not add claimed savings arithmetically. Final KMB SHA256 3fbe3d7de59f58e648f0cb0a7e4f81e0369e79338380d0609f071725a84976a2.

| Metric | Exact public QV2 | Integrated |
|---|---:|---:|
| Q | 889 | 889 |
| Static paid | 333684 | 333673 |
| CCX | 324840 | 324830 |
| CCZ | 8004 | 8003 |
| HMR | 65337 | 65299 |
| Ops | 58413215 | 58413205 |
| Native paired 1024 ordinary mean paid | 333238.90625 | 333228.9501953125 |

Native ordinary paired 1024: zero value, phase, mask and raw output differences/errors. HMR stream changes, so the paid difference is a sample estimate. Independent coupled-history replay, 2048 ordinary/uniform/dense inputs: #550 cdc0f165... versus integrated candidate, zero value/mask/raw phase differences; exactly 682454323 total paid for each. HMR count 65337 -> 65299. No correction of inherited mixed-input failures claimed. No official score, no submission, no adoption or merge.

Local Lean 4.35.0 passed for #550 (run 46734621652) and #548 (run 46733331267). Neither proves complete decoder semantics. Reproduction archive includes the full compressed integrated KMB, both transformation passes, coupled replay, native receipts and upstream LICENSE/NOTICE.

Credit Matt Liston QV2 and original Syed Asad Ali et al.; retain Apache-2.0 attribution.
