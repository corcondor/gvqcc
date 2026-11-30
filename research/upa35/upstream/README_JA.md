# UPA35: Unified Polynomial Adjoint, Gray非依存DQI新規設計

研究用。**完成DQI・採用版・提出版ではない。** 新規の局所位相カーネルを独立C++で検証した。公式KickMix・Lean・102400ショット・スコアは未実行。既存KMBは回路生成の親として使っていない（KMBフォーマットのmagicと独立リーダーの仕様のみ継承）。

## 統一仕様
F=GF(2^12), modulus 0x1053、primitive element 2。合法入力モデルはr<=35、相異なる非零根 x_i、非零振幅 e_i、S_j=sum e_i*x_i^(j+1), j=0..69。P=prod(1+X/x_i), P(0)=1、deg P=r。S(X)=sum S_j X^(-j-1)=sum e_i*x_i/(X-x_i)。N=polynomial_part(P*S) はdeg<rで最初の70語から計算できる。P square-freeかつP(0)=1なので r>0なら gcd(X P', P)=1。A=N*(XP')^(-1) mod P。各根で A(x_i)=e_i。逆変換はN=XP'A mod P とN/PのLaurent展開。r=0はP=1, A=0。Pの定数係数は固定、P1..P35とA0..A34をゼロパディングし840bitに格納する。次数・重みの測定不要。古典参照コードはBMと拡張Euclidでchartを構成し、根・振幅・公開マスクはchartの入力に含めない。量子版の可逆変換は未実装。

## 局所位相KMB
`PA` register: 840 quantum bits, P1..P35 (420), A0..A34 (420), little-endian polynomial basis. `M` register: 49140 classical public bits; M[12*k:12*k+12] pairs with A(2^k) by bit parity, k=0..4094. This is a custom research ABI, not claimed to be the official task register/order. A mapping to actual official mask convention is still required. 23 clean scratch lines: 12 for ~P(x), 1 for h=parity(A(x)&M_x), 10 temporary ANDs. At each nonzero x compute 10 CCX and one CCZ to apply the root-selective phase on h. Reverse temporary ANDs via HMR + conditional CZ, resetting private classical coin; uncompute h and ~P(x). Transport each coefficient by the fixed field multiplication 2^j using CX/SWAP; after the full 4095-point orbit all coefficients return to their original values. No input-dependent classical branch on quantum data. HMR phase correction cancels for every measurement history, and no randomized zero test is used. Quantum width 863. Exact local map on any computational basis PA and public mask: multiply phase by (-1)^sum_{x:P(x)=0} parity(A(x)&M_x), preserve all PA, clear scratch. Linearity extends it to superpositions.

## Validation
288 independently generated legal supports (8 per weight 0..35), random nonzero field amplitudes, independent random 49140-bit masks. Reference chart compared with known locator and true root amplitudes; inverse chart restored all 70 syndrome words. The serialized KMB is read and simulated independently from the generator in `replay.cpp` (AVX512 evaluator). 288 cases * 2 HMR seeds = 576 shots. All value, phase, scratch, classical errors zero. No prior failure panels were used, no original-syndrome quantum conversion was tested. Header/ABI checked by independent parser, not official SDK.

Gate counts: 40950 CCX + 4095 CCZ = 45045 paid (both static and executed), 40950 HMR, 23533965 instructions. 863Q for this kernel only. Raw SHA256 26c4f50566f9c6561b313017c49ddce6b7ea759696a890022f1df545daf7e3cc.

## Reproduction
Linux C++17, AVX512 with VPOPCNTDQ, zstd. The source produces fresh synthetic cases deterministically. The compressed circuit is included.
```
g++ -O3 -std=c++17 unified.cpp -o unified
g++ -O3 -std=c++17 -march=native replay.cpp -o replay
./unified cases cases.bin
./unified generate phase863.kmb
sha256sum phase863.kmb
./replay phase863.kmb cases.bin
```
Or decompress phase863.kmb.zst using zstd -d. JSON receipts are included. No external data, SDK or previous full circuit necessary to reproduce this local experiment.

## Remaining full circuit
Need a coherent fixed-width reversible transform S<->(P,A), covering variable degree without measuring quantum data; all-domain legal-state invariants, mask mapping, clean ancillas, official validation. At 316000 paid target, phase kernel leaves <=270955 paid for both transforms combined; at 896Q target, at most 56 workspace bits above the 840-bit data bank. This is a budget, not a measured complete circuit. No score claim or submission. Related prior direct-mask math: https://github.com/corcondor/gvqcc/pull/308 .
