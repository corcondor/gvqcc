# 位相判定に使わない座標の測定前倒し

親は900Qの1b924188。六つの位相判定で参照する17ビットと、別区間の19ビット判定を維持した。各区間の後ろに並ぶX基底測定のうち、17ビット判定が参照しない4〜5本を先に測り、リセット後の量子線を補助線として借りる。これで各区間の使用可能な補助線が8〜9本から13本になる。借りた量子線を回路がゼロに戻した後、元の測定位置にはゼロ線へのリセットを置く。 [実装](source/work/public-maoxin-chem/phase_loan.py) · [6区間の原票](receipts/phase-loan-45a1eb5f/phase-loan.json)

位相判定を $P(x_1,\ldots,x_{17})$、判定に使わない座標を $y_j$、そのX基底測定を $r_j$ と置く。寄与する位相指数は $P(x_1,\ldots,x_{17})\oplus\bigoplus_j r_j y_j$。$P$ が $y_j$ に依存しないため、これらの測定を先に実行できる。早い測定スロットと元の測定スロットを対ごとに交換し、参照される他の測定の順序を保持する。二回の交換は恒等なので、独立一様な測定履歴に一対一の対応がある。放出された量子線を使う多重制御位相は、任意の判定ビットと補助線の測定結果について符号を記号的に照合し、借りた線がゼロに戻ることを検査した。 [測定に基づく積の消去](https://doi.org/10.22331/q-2018-06-18-74)

## Native KickMix

900Q全回路の非圧縮SHA-256は 45a1eb5f0ab4a0a06a324fe0af56eca14c920fe7993445ddd9c16db6fdea2d78。250,789,555命令、317,587古典ビット。静的paidは318,421から318,394へ。通常の同一入力・同じ初期測定seedの1,024件で **315,760.84570 → 315,757.26367 paid**、復元・位相誤りは0件。強制ストレス512件も含めて、親子の全量子出力、公開マスク、生の位相ビットが一致した。加速なしの最初の256件も照合した。 [Native原票](receipts/phase-loan-45a1eb5f/paired.json) · [全KMBのSHA照合済み復元差分](deltas/GVQCC_900Q_phase_loan_17_delta.zip)

## 公式両salt

各回路の非圧縮SHAを使い、各saltで102,400件を固定版の公式検証器に通した。位相誤りは復元成功例で数えた。

| salt | 親の平均paid | 候補の平均paid | 平均paid差 | 候補の復元・位相誤り | 判定 |
| --- | ---: | ---: | ---: | --- | --- |
| 既定 | 315,822.43 | 315,815.74 | -6.68 | 1・2 | PASS |
| notebook-verification | 315,822.35 | 315,816.88 | -5.47 | 4・2 | PASS |

[候補の公式原票](receipts/phase-loan-45a1eb5f/) · [親の公式原票](receipts/guarded-projection-17/)


測定スロットの交換が自己逆であることと、独立な位相寄与の交換をLean 4.35.0で確認した。 [Leanの局所補題](source/work/public-maoxin-chem/PhaseLoan.lean)

## 公式の誤りの対比較

候補で誤りが出た9バッチ（2,304件）を両回路に同じ入力・初期測定seedで再実行した。復元・位相誤りは親5・4件、候補5・4件。候補で新たに失敗した入力0件、修正0件、全量子出力または生の位相の差が出たバッチ0個。各saltの最初の失敗バッチは、加速なしのNativeでも公式原票と一致した。 [対比較の原票](receipts/phase-loan-45a1eb5f/official-error-pairs.json) · [再生コード](source/work/fda-paid/replay_phase_loan_witnesses.py)

公式の平均実行paidは両saltで減少した。回路ごとに公式入力が変わり、誤り率を含む採点費用は親を上回った。

## 通常入力での再検証（2026-12-11）

900Qの候補回路を差分ZIPから再構築し、非圧縮KMBのSHA-256を照合した。通常回帰では親回路と同じ入力・初期測定seedで実行した。平均paidは親の 315,760.85 から 315,757.26 へ減少し、全量子出力と生の位相ビットが一致した。

| 検証 | 件数 | 平均paid | 復元誤り | 位相誤り | 公式判定 |
| --- | ---: | ---: | ---: | ---: | --- |
| 通常回帰 | 1,024 | 315,757.26 | 0 | 0 | — |
| default | 102,400 | 315,815.74 | 1 | 2 | PASS |
| notebook-verification | 102,400 | 315,816.88 | 4 | 2 | PASS |

公式両saltの全800バッチで、入力・測定seed、実行paid、復元・位相の誤り件数、ゲート数が前回の原票と一致した。 [通常回帰の原票](receipts/phase-loan-45a1eb5f/ordinary-recheck-20261211/paired-ordinary.json) · [公式集計](receipts/phase-loan-45a1eb5f/ordinary-recheck-20261211/official.json) · [公式バッチ原票](receipts/phase-loan-45a1eb5f/ordinary-recheck-20261211/) · [再実行コード](source/work/fda-paid/recheck_phase_loan_ordinary.py)
