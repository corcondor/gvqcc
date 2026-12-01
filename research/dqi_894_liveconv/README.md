# 894Q fixed-profile — live inverse cache + #502 mask gauge

Exact #500 and #502 parents. Retain cache across read-only convolutions using an invertible evaluation coordinate inside the first input array and the free 12-bit temporary word for the other. Restore both. Transport cached inverse and all norm coordinates under Frobenius. Converter cache lifetimes 87 -> 71 per direction, 32*66 = 2112 fewer unconditional CCX. No additional qubits. Fusion checks every serialized operand stream of both replaced stages and preserves the gauge and other stages.

| profile | #500 dense | #502 dense | this dense | instructions |
|---|---:|---:|---:|---:|
|34|248613|247913|245801|19767442|
|33|252993|252293|250181|19859840|
|30|268221|267521|265409|20284336|
|26|299265|298565|296453|21308300|

All four new dense panels (1024 each), profile34 uniform (1024) and mixed (2048): five error counts zero. Profile34 uniform 245794.519531; mixed 239122.371094. Non-gauge profile34 246501 dense, 1024 checks zero. Isolated transported cache independently checked for all 4096 values and 30 formal HMR phase coefficients for each of Frobenius powers 1 and 11, zero errors. The mixed panel matches #500 batch ranges but not necessarily #502 historical mixed. Static paid of fused profile34 is 246501, distinct from dense executed 245801.

Use the exact #500 working tree and prior coset/Frobenius research archive, generate the original retained stages with retained_full.py and resume_retained.py if absent. Run PYTHONPATH=base:base/parent python cache_conv.py then python fuse502.py /path/to/exact_PR502.zip. Full independent C++ replay scripts and new binaries in accompanying archive. Local Lean identities and resource accounting, not full circuit proof.

Research only: fixed weight-35 Padé/unit-gap profiles; general all-weight DQI and exact authenticated Kaggle 33.47371 package unavailable. No official score or submission. Source comparisons: #501 19-paid GF64 inverse not transplanted (retained-cache erasure contract differs); Matt Liston public 889Q full DQI has 333238.013 mean paid and three errors, not competitive as a replacement. Literature: Gidney arXiv:1904.07356; Giorgi/Grenet/Roche arXiv:2002.10304; Dumas/Grenet, Fast in-place accumulation, JSC 134 (2026) 102523. Apache-2.0 inherited NOTICE.
