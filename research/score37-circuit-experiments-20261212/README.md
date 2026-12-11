# 900Qを基準にした37点向け回路実験

[実際に受理された提出を基準にした追試](followup/README.md)に、提出時のハッシュと、Chemistryのランク削減・InvSqrtのゲート削減の結果を追加した。

DQIは復元修正済みの900Q全回路 `ecc4edfd` を比較基準にした。評価点での復号、逆平方根の2表現、Chemistryの2表現をKMBにした。今回の削減はDQIの2ピボット部品で確認した。全DQIへの接続と総合スコアの更新は未達。 [900Qの全回路と原票](https://github.com/corcondor/gvqcc/releases/tag/dqi900-restoration-ecc4edfd)

| 実験 | 実回路の範囲 | 検証と費用 |
| --- | --- | --- |
| DQI 評価点Modular Approach | 891Q、70症候から2ピボットと残差対1点 | Native固定256件で残差・入力復元・補助線の誤り各0。部品の静的paid 3,111 → 1,143 → 948 |
| InvSqrt radix-8 | 全位相回路、325Q | Native 1,024件、位相・復元・補助線の誤り各0。356,304 Toffoli、角度合成前の時点で費用超過 |
| InvSqrt Tensor Train | 全位相回路、47Q | Native 1,024件、位相・復元・補助線の誤り各0。137,852 Toffoli、非Clifford非T回転66,920 |
| Chemistry 固定二体因子の双対と再符号化 | 全ANGLE 10本、最大103Q、ブロック符号化737Q | 公式検証器の両saltで各78,016ショットPASS。費用3,166,001,435.86 |
| Chemistry 混合疎性と共通QROM | 全ANGLE 8本、最大93Q、ブロック符号化440Q | 公式検証器の両saltで各78,016ショットPASS。費用1,545,753,585.00 |

Chemistryの比較親は15バンクの `67ed69d8` で、費用242,778,329.13、ブロック符号化405Q。今回のChemistry 2案はいずれも比較親の費用を上回る。Kaggleへの提出や採用は行っていない。 [比較親の原票](receipts/chemistry-parent.default.json) · [SHA-256台帳](manifest.json)

## 37点の試算が示す改善量

`33.71001` は過去に記録されたローカル総合値を丸めた比較値。公式の三課題の改善率の幾何平均から、37点には三課題の費用の積を0.75626059倍にする必要がある。900Qから889Qへ幅だけを落としても、DQIの実行paidと反復係数、他の2課題の費用が同じなら33.98751点相当。900Q・315,000 paidでも同じ仮定なら33.73973点相当になる。 [公式採点式](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/overview/evaluation) · [過去の総合値の由来](https://github.com/corcondor/gvqcc/pull/681) · [再計算原票](receipts/score-scenarios.json)

| DQIの仮定 | 900Qのまま残り2課題に必要な均等費用削減 | 889Q時に必要な均等費用削減 |
| --- | ---: | ---: |
| 315,000 paid | 各12.92% | 各11.84% |
| 285,000 paid | 各8.45% | 各7.32% |
| 260,000 paid | 各4.15% | 各2.97% |
| 250,000 paid | 各2.25% | 各1.05% |

900Q・315,834 paidからDQIだけで37点を狙う場合、幅と反復係数が一定なら約238,853 paidが必要。315kは実回路を改善する途中の目安になる。誤り数が変わる候補は公式の反復係数から費用を計算し直す。Kaggleのルールと検証器を参照し、FCIDUMPや公式データファイルは収録していない。 [競技ルール](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/rules)

## DQI 評価点での鍵方程式

GF(4096)の公開70点を \(A\) とする。\(L_A(X)=\prod_{a\in A}(X-a)\) とおくと、\(Z(a)L'_A(a)=a^{-1}\) なので、70個の症候から \(u_a=r_a/Z(a)\) への固定変換は \(S_j=\sum_{a\in A}Z(a)u_aa^{j+1}\) の逆写像になる。840ビットの正則な二元行列を行基本変形で合成し、補助データレジスタを置かずに変換した。基底変換は片道346,116命令でpaid 0。 [Tang・HanのModular Approach](https://arxiv.org/abs/2207.11079) · [従来の部品と親ABIの統合台帳 #683](https://github.com/corcondor/gvqcc/pull/683)

\(B(a)=u_aP(a)\) を課し、\(\max(\deg P,\deg B+1)\) と先頭位置でピボットを選ぶ。非零の不一致量で他方の行を消去するため、ピボットごとの逆元を使わない。古典参照は70点すべてを処理して重み0〜35の216件でロケータの根と鍵方程式を照合した。物理回路は最初の2更新を実行して公開点42番の評価残差対24ビットを出し、入力840線と作業線27本を戻す。任意データ40件も加え、最初の2不一致量がゼロの側を含めて検査した。 [Native原票](receipts/evaluation-rank42-shared.json)

GF(8)上の7点補間と6積の小乗算を使い、GF(4096)の各積を42 CCXにした。入力基底144組でKickMixの乗算表と一致した。既存の半次数Bézout研究もGF(4096)を42 CCXで実装済み。今回の削減はこの評価点ABIに対して積を置き換え、2つの積を線形和からまとめて計算し、分岐間で同じ積を共有した結果である。部品の数字は900Q親の全回路paidに加減できない。残る68更新、任意の公開マスクによる位相、逆計算を同時に接続するところが未実装。現構成の891Qは残差1点の幅で、残差を全点別に保持する割付では900Qを超える。 [既存42 CCXと物理照合](https://github.com/corcondor/gvqcc/blob/e2952ff47b240c44937867a87f3a747b51b802c0/research/dqi900-paid-reduction-20261210/HALF_BEZOUT_KARATSUBA.md) · [元の実装](receipts/evaluation-two-pivots.json) · [42 CCX接続版](receipts/evaluation-rank42.json)

## InvSqrt 直接位相を作る2表現

radix-8では各桁の候補 \(b=1,\dots,7\) に対し、現在の \(P=xy\) と残差 \(R=2^{72}-xy^2\) を使って \(R\ge 2^{j+1}Pb+2^{2j}xb^2\) を比較した。比較結果を3ビットにまとめ、確定した桁から位相を与えた後に逆計算する。論文の丸め式ハードウェアを移植した構成ではなく、可逆な整数比較で同じ基数を実装した。Vercel上の独立Pythonでも4,100入力の整数残差と結果を照合した。 [Radix-8 Digit-by-Rounding](https://www.acsel-lab.com/arithmetic/arith20/papers/ARITH20_Butts.pdf) · [実KMB検証](receipts/radix8.verification.json) · [独立整数検証](receipts/vercel-independent.json)

Tensor Trainは先頭1と仮数上位7ビットで係数行を選び、残りを次数2の多項式として扱った。状態 \((1,t,t^2)\) は各入力ビットで \(t\leftarrow t+w_i b_i\) と更新できるため、この区間内のボンド階数は3。物理回路ではその縮約を一次・二次の位相に展開した。階数は区間内のテールについての値で、全入力テンソルの階数とは異なる。既存の#679は36Q回路の内部復元デコーダーに対するテンソル分解で、逆平方根関数を置換する今回の回路とは測定対象が異なる。 [既存の#679](https://github.com/corcondor/gvqcc/pull/679) · [実KMB検証](receipts/tensor-train.verification.json)

公式の合法入力3,133,452個を算術モデルで全数検査し、位相誤差／許容誤差の最大はradix-8が0.432、Tensor Trainが0.309。Native実回路は各1,024件でモデルと一致。公式200,540,928ショットの全実回路検証は未実施。実KMBの静的有料ゲートだけで、参照した36Q系統の1,432.25期待paidを超える。 [36Qの比較値と帰属](https://github.com/corcondor/gvqcc/pull/679) · [Kaggleの比較ノート](https://www.kaggle.com/code/mizeroluckygall/quantum-circuits-33-210-shorter-chem-loaders)

## Chemistry ギャップ制約と共通ANGLE

比較親は \(E_{\mathrm{gap}}=3.914898000050016\) Ha。公式条件 \(E_{\mathrm{gap}}>3.914898\) Ha があるため、この親のギャップをさらに15%下げる試算は採点できない。今回の双対は二体因子・対称性シフトを固定した一粒子PSD部分 \(0\preceq P\preceq I\) のみ。\(W\) を消去した双対下界を計算し、主双対差0.34577009を得た。制約なしの近傍解は3.75173494 Haで下限外。下限近傍で係数を選び直し、1体Givens角を10ビットで再構成した版では \(\lambda_{\rm eff}\) が46.86152787から46.86152184へ下がったものの、ANGLEとPREPAREの費用が増えた。元7ビットANGLEを保持する再重み付けの探索でも費用改善は得られなかった。 [公式Chemistry検証器](https://github.com/Inzainos/quantum-circuit-compilation/tree/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/dfthcsos) · [v2RDMとSOSの論文](https://arxiv.org/abs/2602.05069) · [既存の#153](https://github.com/corcondor/gvqcc/pull/153) · [双対の原票](receipts/chemistry-dual.default.json) · [既存ANGLE保持の探索](receipts/chemistry-dual-fixed-loaders-screen.json)

混合版は許可されたDFTHC形式の中で、密な係数ブロックと、直交変換で係数行を一成分に集中させたブロックを混在させた。拡大Gram行列の差は最大 \(1.78\times10^{-15}\)。9ブロックの反射を比較し、費用を改善する反射がなかったので、最小の費用増で疎化する候補を実測した。各ANGLEではアドレスを共有し、ブロック内で代数標準形か個別参照を選択した。公式の前バンクから現バンクへのXOR遷移をロードする。論文の独立したSPSFブロック符号化を追加した構成ではなく、DFTHC互換の混合係数と共有ANGLEの回路実験である。 [混合分解の論文](https://arxiv.org/abs/2611.05603) · [回路生成原票](receipts/chemistry-mixed.build.json) · [公式検証](receipts/chemistry-mixed.default.json)

## 再現

Python 3.12、KickMix 1.0.0、NumPy 2.5.5、SciPy 1.16.1を使用した。公式検証器を置いたディレクトリと、マニフェストで指定した15バンク版のChemistry親を用意する。

```sh
python src/score_scenarios.py
python src/evaluation_decoder.py evaluation.kmb --field-kernel rank42-shared
python src/invsqrt.py radix8 radix8.kmb
python src/invsqrt.py tensor-train tensor-train.kmb
python src/verify_invsqrt.py radix8.kmb OFFICIAL/invsqrt/verify_submission_invsqrt.py
python src/verify_invsqrt.py tensor-train.kmb OFFICIAL/invsqrt/verify_submission_invsqrt.py
python src/chemistry.py dual OFFICIAL PARENT_CHEMISTRY dual
python src/chemistry.py mixed OFFICIAL PARENT_CHEMISTRY mixed
python OFFICIAL/dfthcsos/verify.py dual
python OFFICIAL/dfthcsos/verify.py dual --salt notebook-verification
python OFFICIAL/dfthcsos/verify.py mixed
python OFFICIAL/dfthcsos/verify.py mixed --salt notebook-verification
```

GitHubの `tapes/` に生成済みKMBを収録した。Chemistryの `submission.npz` は親を固定した生成器で再生成できる。チャットの保存ZIPには両候補の生成済み `submission.npz` も含む。 [ハッシュ台帳](manifest.json)
