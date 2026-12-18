# 36Q 逆平方根の往復位相と q7、化学 Bank 5 の共同合成

2026-12-18。[研究ノート](../README_ja.md) ・ [実験台帳](../EXPERIMENT_LEDGER_ja.md) ・ [比較親と既往探索](../verified-3156-qrom/README_ja.md)

## 検証済みの値

| 系統 | 今回の比較親 | 検証済み paid | 期待費用 | 目標まで |
|---|---:|---:|---:|---:|
| 逆平方根 36Q | 1,386.390625 | **1,386.140625** | **58,489.205956** | 6.140625 |
| 化学 ANGLE 128Q、全体 405Q | 3,156 | **3,156** | **241,677,551.841763** | 6 |

逆平方根では一般角回転 33、期待 T 10.875 を維持し、命令数を 75、反応深度を 2 減らした。全 3,133,452 入力で測定結果を独立な形式変数として検証し、公式検証器でも 2 salt 各 200,540,928 ショットを通過。D1560 からの累計は −0.625 paid、−22.50。化学は 3,160 からの前回の −4 paid、−151,831.350301 を維持。Bank 5 の診断はこの値に加算していない。Kaggle への提出、main への統合は行っていない。公開対象は生成器・検証コード・集計・証明で、KMB、NPZ、提出用 ZIP、採点原票は含めない。

## 実装と棄却条件

1. **採用した逆平方根の変更**。[往復位相の生成・検証](invsqrt/README_ja.md)。往路の線形結合と復路の q31 の一致を使い、既存 CSWAP の前後で q25 と q31 に同じ差を作る。往復の CZ で差だけに作用し、既存符号への影響を相殺する。最後の条件付き CCZ の期待 1/4 を取り除いた。期待費用差は −9。q7 解放を使わない。
2. **q7 の圧縮と復元**。[圧縮核と重み付き次数の証明](affine/README_ja.md)。保持する 3 本を自由なアフィン基底で選んでも、指定した 14 座標とその 3 本から 7 積で復元できない。最高次数だけで通る例があるため、一段下の項も同じ空間から出る制約を使った。[直接検算](affine/direct5_ja.md)で最後の延長 16 件の不成立を確認した。
3. **q7 と既存算術積の共有**。[既存積 10 本の組合せ](sharing/README_ja.md)。直前の 8 積と、後続から分母だけで先行できる 2 積の全 45 組で追加 6 積を除外。任意の線形結合は別問題であり、[448 点の偶奇証明書](sharing/witness/README_ja.md)で候補平面を絞る。行番号は比較親のもの。採用版では当該領域は 75 行前へ移る。
4. **Bank 5 の式・生成順・消去順**。[先頭 81 積を保つ 228 積解](bank5/logic/README_ja.md) と [2 種類の実回路検査](bank5/life/README_ja.md)。積 72 を省いた解は全 228 積と 134 回の HMR を実装、幅は 165Q。積 0 を省いた別解では先頭 133 積を 128Q で実装し、15 回の HMR を検査。残り 37 方向と 58 出力積は関数値で照合した。前者の後半と後者の前半は基底も削除積も異なるため、単純に接続できない。
5. **Bank 5 の独立な切断実験**。[順序と制御の検査](reading/README_ja.md) は [以前の固定候補](../verified-3156-qrom/experiments/bank5/bank5_wide.json) が対象。最後の 3 積の選択 5,456 組と、各出力積の第 1 制御の候補延べ 76,948 本を調べた。制御を固定した幅指標の最小 178 は、別の分解を採る 165Q 診断の下界にはならない。

## 資料から取り入れた検査

[林の講義ノートを用いた計算](reading/diagrams/hayashi_ja.md)では、二つの添字群をまたぐ 1 層の分離積を調べた。q7 は入口 10 本、出口 9 本が必要十分。Bank 5 の完全な 8 × 144 点では少なくとも 151 本が必要。8 行のうち 1 行を保留したとき、残る高位の階数はどれも 143 で、ランク 1 の非零方向が現れるのは x=5 を保留した場合のみ。この違いは既存回路の積の順序に依存しない。多段の AND や測定を許す一般回路に、これらの本数をそのまま適用することはできない。

| 指定資料 | 読解範囲と記録 |
|---|---|
| [Zeta-walker/math-notes](https://github.com/Zeta-walker/math-notes) | [数論的テンソル幾何入門 214 頁、20 章と付録](reading/chapters_ja.md) |
| [Arithmetic Tensor Geometry Done Right](https://perelmanai.github.io/atg/book.pdf) | [1〜66 頁](reading/perelman_early_ja.md)、[67〜126 頁](reading/perelman_late_ja.md) |
| [算術的テンソル幾何とファインマン図](https://hayashiyus.github.io/books/atg-feynman.pdf) | [全 28 頁、切断と分離積の実験](reading/diagrams/hayashi_ja.md) |
| [unaoya](https://unaoya.github.io/tensor-geometry/) | [公開 5 編、全 48 節](reading/diagrams/README_ja.md) |
| [takehirokishi](https://github.com/takehirokishi/arithmetic-tensor-geometry) | [解説 PDF 全 10 頁、版間の式の違い](reading/README_ja.md) |
| [kentoo8/penrose-cards](https://github.com/kentoo8/penrose-cards) | [本文全 11 章と回路への対応](reading/diagrams/README_ja.md) |

教材本文を分担して通読した。PDF は抽出本文を使い、一部の図・式を原画像と照合した。全図の点検、Lean コード全行の精読・実行、全対話実験の操作、引用文献の全点精読は含めない。上の有限回路の結論には入力・等価性条件・計算ログを付け、教材中の漸近的な主張から直接 paid を導出することは避けた。
