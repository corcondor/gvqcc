# Exact public QV2 889Q coherent return (research only)

Parent: SHA256 3c03fa53dd86be8e2ea3caa5d37597d371bc49426605a57a6ae8d31adc3c2ef3
Joint candidate: SHA256 61df70fd1e21d1a84edee7e79b91f498342442fe7a63271316113e48889a8b1a

Native KickMix 1.0.0, 4096 paired inputs and simulator seeds, including 2048 benchmark-distribution, 1024 uniform weights and 1024 weight-35:
| metric | parent | candidate |
|---|---:|---:|
| qubits | 889 | 889 |
| instructions | 58413215 | 58413285 |
| static paid | 333684 | 333674 |
| CCX | 324840 | 324831 |
| CCZ | 8004 | 8003 |
| CSWAP | 840 | 840 |
| HMR | 65337 | 65337 |
| mean executed paid | 333238.533203125 | 333229.03515625 |
| value errors (mixed) | 420 | 420 |
| phase errors on value-correct shots | 0 | 0 |
| mask errors | 0 | 0 |

Raw paired outputs (syndrome, ancillas, phase, public mask): zero differing shots.
Ordinary panel 2048/2048 value/phase clean on both. The original decoder's 420 mixed-panel failures persist; NOT a zero-error candidate. No official score or 102400-shot claim. No submission or merge. This is not the current Kaggle q36c baseline.

New pass: symbolic Boolean affine forms with exact equality and conservative fresh opaque atoms; identify repeated quadratic products modulo an affine chart; borrow provably zero untouched hosts; reuse product; clear host by CNOT from initially clean terminal target and affine correction. Scanned 281870 unconditional CCX occurrences, 775 repeated groups, 804 repeated pairs, 240 clean-ending pairs, 101408 host windows, 172 candidate chains; accepted nine clean-ending two-occurrence chains, no physical host hops needed. The independent affine phase batching saves one CCZ (same saving as earlier PR536). Coherent-only 2048 mixed shot test: 333238.5068359375 -> 333229.5068359375, all paired output mismatches zero, inherited value errors 229 on both.

Certificate coordinates refer to the phase-batched intermediate KMB SHA256 87a538f53860ef97cf9dcf92797b1cea30bf504fb74df3711432d76ce3803490, not the raw parent. Zero-indexed gate positions, half-open host cut interval (end is exclusive for original gates):
```csv
first,last,occurrences,hops,clean_end,paid_saved,hosts
45407231,45407309,2,0,1,1,868:45407231:45407310
45407233,45407311,2,0,1,1,881:45407233:45407312
45407239,45407317,2,0,1,1,884:45407239:45407318
45407241,45407319,2,0,1,1,885:45407241:45407320
45407237,45407315,2,0,1,1,879:45407237:45407316
45407247,45407325,2,0,1,1,886:45407247:45407326
45407235,45407313,2,0,1,1,877:45407235:45407314
45407245,45407323,2,0,1,1,878:45407245:45407324
45407243,45407321,2,0,1,1,870:45407243:45407322
```

The separate reproduction archive contains actual full KMB, C++ passes and raw native receipts. Lean verifies local identities only (not parser, host certificate soundness or decoder semantics). Public QV2 upstream Matt Liston, Syed Asad Ali et al.; see original Apache-2.0 LICENSE and NOTICE in archive. Runtime is the available KickMix 1.0.0 wheel, not the historical exact official engine. The 33-site norm-closing 115->98 paid substitution was not applied: no six extra clean work lines were available at the 889Q boundary.
