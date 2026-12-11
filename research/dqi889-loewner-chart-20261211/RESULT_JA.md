# 889Q / <315k: 二剰余類 Loewner–Cauchy chart と共有35症候（研究版・未採用）

2026-12-11 JST。所有者の依頼に基づく論文・既存成果横断調査と独立有限体実験。AGENTS.md blob 69c579cadae50cf5a500fd2411d8bd0dec1e9af4 の第一段階条件を尊重。V2 bdbf9eb3 は未採用、全重みで位相誤りあり。本記録は新しい全KMBではない。main / 提出は変更しない。

## 予算

V2 の raw-S 抽出 367952 paid/way、商 69790/way、走査45045。位相側を同費用で一般化できたと仮定した場合のみ 184625 paid となる。片道抽出の予算は <315k なら65187、300kなら57687、285kなら50187。rank42 の単純積に換算すると315kでは1552積相当（逆元、制御、消去を含めると実際の余裕は小さい）。#303 の古典平均1987.73積は単純42倍で83484.66、可逆化前から予算に乗らない。別回路のpaidを直接加減しない。

## 数学的な新しい接続

K=GF(4096), modulus 0x1053, gamma=2. 35 divides 4095. Choose alpha=1, beta=gamma^35=299 and two disjoint 35-point cosets A,B with X^35=alpha,beta. Define M=(X^35+alpha)(X^35+beta), U=sum_{k=1..35} S_k X^(35-k), W=sum_{k=36..70} S_k X^(70-k), F=sum S_k X^(-k)=N/P, P monic minimal true locator. Define T=polynomial part(M F)=X^35 U+W+(alpha+beta)U. Then T(A)=eval_A(W+beta U), T(B)=eval_B(W+alpha U), exact invertible 70-word linear transform. Multiplication by constants and fixed evaluation are GF(2)-linear, hence can be synthesized with CX and no paid. No chart KMB emitted.

Loewner L_ij=(T(x_i)+T(y_j))/(x_i+y_j) for x_i in A, y_j in B. H_ij=S_(i+j+1) for i,j=0..34. With V_A[j,i]=x_i^j and V_B similarly, (V_A^-1 H V_B^-T)_ij=x_i y_j/(alpha beta) L_ij. Proof: V_A^-1[i,j]=x_i^(-j) since 35=1 in characteristic2. Multiply sum S_(i+j+1)x^(34-i)y^(34-j) by x+y; interior terms cancel, boundary terms beta U(x)+alpha U(y)+W(x)+W(y) remain. Thus rank(L)=rank(H)=w even when true support intersects A,B. This is not fixed support assumption.

P T+R=M N with deg R<w. Conversely, for Q nonzero deg<=35 and C=QT mod M with deg C<=34, writing QT+C=MV and MF-T=O(X^-1) gives QF-V=O(X^-36). First 35 negative coefficients vanish; by Vandermonde and nonzero amplitudes Q vanishes on each true pole. Thus monic minimal Q=P. Retain relation module, do not assume gcd(P,R)=1: at a true pole that is a node of M, P and R can both vanish. For all masks, do not discard T before recovering original N.

## 35 protected moments and rotating chart

Instead of storing T(A),T(B) plus U (105 words), store U (35 words) and tA=T(A) (35 words); W=eval_A^-1(tA)+beta U. The other representation tB=eval_B(eval_A^-1(tA)+(alpha+beta)U) and inverse are fixed linear operations on this pair. The nonlinear extractor may overwrite the second bank with P only if it preserves all information and allows inverse. Once P known, N=high_{>=35}(P U) shifted by X^-35, because lower terms of M*N and R have degree<=69. This uses the actual original amplitudes even when M has a common root with P. Original S36..70 are uniquely recovered from P and U by the locator recurrence. CPU evidence of an 840-bit data representation, not a physical algorithm or all-input fixed-degree padding proof. #213 6174-paid transposed triangular shear is a candidate for the numerator interface; physical ABI equality not established.

## Block interpolation: tested reference and cost rejection

Maintain shifted-degree (1,0) two-row relation basis for constraints R(x)+T(x)P(x)=0. Start identity. At leaf with residuals (a,b), choose nonzero pivot of smallest shifted degree (tie lower leading position); multiply pivot row by X+x and add lambda=other/pivot times old pivot to other row. det of leaf is X+x. Recursively solve left, evaluate left transfer on remaining nodes, use projective residual ratio (including infinity), solve right with updated shifts, multiply two transfer matrices. det for each block is known product of its nodes. It is nonzero at all unprocessed nodes, and exact rank1 at each consumed node. At processed node, U_block(x)*(1,t)^T=0; hence two columns share a rank1 factor. Use this to research implicit one-row transfers and avoid general 2x2 merge and separate normalized transport. Not a proof of cheap reversible factor recovery.

The CPU reference tested all weights, forced leading zeros and collisions. 70 leaf updates, exactly 227 right-node transports per case. A nominal finite chart transform with three field products and one inverse costs 3*42+87=213 in the model, so 227*213=48351 before all cleanup, leaf inverses and transfer construction. Remaining first-stage budget 16836. Actual degree-informed naive rank7 pointwise polynomial matrix merge model alone ranges 2317..3507 field products, mean2937.739583 (mean*42=123385.0625), and the explicit input/output merge matrices take up to289 coefficient words. Not a physical lower bound, but reject this naive matrix implementation. There were 10 infinity outputs and 5 infinity inputs across the projective transports. 4097 projective points cannot be stored as a single 12-bit word without further representation constraints. Neither assume infinity absent nor use host flags. Need physical schedule for preserving U, restoring pivot choices, streaming/adjoining singular rank1 rows and final numerator/phase. Main objective is eliminating the duplicate matrix and transport calculations, not simply lowering rank7 to rank6.

## Independent executed reference receipts

- loewner_reference.js / receipt.json: 70 GF basis inputs, 85750 Loewner matrix coefficients, full chart rank70; 288 cases, including 140 forced leading valuation and 170 cases intersecting selected nodes, exact EEA reconstruction of P,N and rank in all cases.
- block_projective_reference.js / block_receipt.json: independent 288 cases, 140 forced valuation, 162 node intersections, shifted degrees and det M, exact P,N in all cases. Nominal merge model and infinity events above.
- protected_chart_reference.js / protected_chart_receipt.json: 70 basis roundtrips; independent 288 cases including 140 forced valuation and 175 intersections; chart switching, high-product numerator, 35 retained moments reconstruction all exact.
All CPU reference, not Native KickMix/physical paid, no new KMB or official shots. New Lean not executed. Do not use fixed panels to select a shortcut.

## Existing repository research audit / reuse targets

- #187 monic key-equation shear 29916→18060 CCX; #213 same ABI 6174 CCX at840Q, native1024/1024, subsequent reciprocal kernel54325 static paid. Use #213 before redoing shear. Neither is a locator extractor.
- #248 variable-degree CF with 35 history bits and root-free squarefree padding, reference correct but controlled schedule 335225 Frobenius +73185 ordinary products; #252 full900Q 13.2M paid; #525 full895Q ~2.966M. Do not repeat unrolled all-profile controlled recursions.
- #285 retained norm/transposed middle product 192924→159264 for fixed paths; #299/#309 history-free Schur converter190110→183642, #304 raw-S prefix285708→281705, inherited high-confluent errors. #300 packed division at870Q, 4386→2370; #303 889Q reciprocal55836 and142-word recursion rejected, strict Lean138. #329 packed continuant reversal fixed-profile. Reuse transposed blocks and deferred gauge, not whole old circuits.
- #338 singular Hankel residual; #339 exact rank/weighted injectivity, source FilteredRankAdmission.lean at 9b8b6cd681e982f7a08dc2de3717e1a9abaff1ad. CI confirmed success 46173842856. Adapt existing theorem to Loewner diagonal conjugation.
- #439/#442 v5 physical locator/weight chart and ghost factor: capture real seam, don't assume existing scratch. #496 inversionless BM4096 CPU cases, naive multiplier count worsened. #661 explicit fixed-filter collision and split weight35 singular profile, CI confirmed 47801734708. #676 Möbius rechart obstruction, local Lean CI confirmed47884423806. A fixed global coordinate transformation does not regularize every profile.
- #625 864Q weighted 4+5 Strassen transfer 2688→2646 paid with dirty target HMR and determinant codec. #668 singular-midpoint CRT 2646→2604 local CCX; CI confirmed47828711797. This is the strongest specific lead for low-rank singular evaluation-point block merge; code has different ABI, not an already-compatible transplant. #655/#671/#672 already adapted in V2; don't count their old savings again.
- #308/#310 mask-adjoint and #352/#653 direct Forney alternatives were researched; avoid returning to per-point inverse scan. Phase-side general degree remains open, so budget above is conditional.

## External primary references / purpose

1. Neiger, Safey El Din, Tran (2026-09-17), Refined complexity bounds for rational reconstruction and XGCD through Padé approximants and Cauchy interpolants, https://arxiv.org/abs/2609.21051 — evaluation-domain recursion, not a reversible implementation; abstract checked.
2. Gohberg, Kailath, Olshevsky (1995), Fast Gaussian elimination with partial pivoting for matrices with displacement structure, https://doi.org/10.1090/S0025-5718-1995-1312096-x — Cauchy-like transformations, not numerical pivot selection in GF.
3. Anderson, Antoulas (1990), Rational interpolation and state-variable realizations, https://doi.org/10.1016/0024-3795(90)90140-8 — Loewner realization; Antoulas, Anderson (1986), https://doi.org/10.1093/imamci/3.2-3.61.
4. Bostan, Jeannerod, Mouilleron, Schost (2017), On matrices with displacement structure, https://doi.org/10.1137/16M1062855 — structured generators and fast products; relevant to rank-one merge.
5. Jeannerod, Neiger, Schost, Villard (2017), Computing minimal interpolation bases, https://doi.org/10.1016/j.jsc.2016.11.015 — shifted-degree adaptive basis and divide-conquer.
6. Tang, Han (2022), New decoding of Reed-Solomon codes based on FFT and modular approach, https://arxiv.org/abs/2207.11079 — finite-field modular solver, classical cost not CCX.
7. Giorgi, Grenet, Roche (2019,2020), https://arxiv.org/abs/1902.02967 and https://arxiv.org/abs/2002.10304 — in-place short/middle products, space-saving inversion/evaluation. Classical memory guarantees not automatically coherent.
8. Gu, Kemeny, Yelin, Lukin (2026), https://arxiv.org/abs/2610.22367 and https://github.com/andigu/uncompute/tree/main/tasks/dqi-reed-solomon — history recovery, measured profile approximation, different fixed mask and width.
9. Gidney (2019), https://arxiv.org/abs/1904.07356 — direct recursive accumulation, avoid materialized products.
10. Bernstein, Yang (2019), https://eprint.iacr.org/2019/266 — fixed-schedule polynomial divsteps as an alternative singular case control.
11. Look-ahead methods for block Hankel systems (1997), https://doi.org/10.1016/S0377-0427(97)00164-7 — block treatment of singular pivots; existing #286/#669 local pivots not general.

Full texts not all read; primary abstracts, public source and identified PR evidence reviewed; no claim of exhaustively reading all 680 PRs. No proof that 65k is achievable. Next admission gate: one physically valid raw-S extraction/reversal with canonical unknown support, <=889Q, variable profile, saved actual KMB and fixed-input/native verification, then integrate and run candidate-specific official salts.
