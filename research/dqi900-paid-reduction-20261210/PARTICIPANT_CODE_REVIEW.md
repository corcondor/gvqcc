# 900Q DQIと参加者の公開実装の比較

## 70症候から始まる全回路の成績

| 回路 | 量子幅 | 命令数 | 既定saltの平均paid | 復元 / 位相誤り | DQI費用 |
| --- | ---: | ---: | ---: | ---: | ---: |
| GVQCC `ecc4edfd` | 900Q | 248,226,140 | 315,821.71 | 0 / 0 | 304,742,991,682 |
| JackVD `710960df` | 899Q | 79,335,296 | 313,186.64 | 0 / 0 | 301,529,172,644 |
| goodpjw2008 v10 `d856de9b` | 900Q | 132,046,295 | 316,113.72 | 2 / 0 | 307,617,949,593 |

いずれも公式検証器の既定salt、各102,400ショット。JackVDの数値はAcceleratorerの公開原票から取得した。DQI費用はGVQCC比で1.05%低く、平均paidの差は2,635.07。各回路のSHA-256に由来する別々の入力での比較であり、共通入力での削減量とJackVDの `notebook-verification` は未確認。JackVDの最大実行Toffoli数は334,085、GVQCCは318,421。JackVDの平均の優位は確認できるが、各演算区間の寄与は測っていない。 [GVQCC公式原票](receipts/restoration/ecc4edfd.official.json) · [JackVDの公開原票](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/29d75b7663af9016936f713fb84ebec2432950cf/evals/2026-12-03-exp140-jackvd-dqi-lead.json) · [goodpjw2008のノートブック](https://www.kaggle.com/code/goodpjw2008/qcc-past-the-one-norm-kink-lb-33-62699)

goodpjw2008のv10では、DQIを組み立てるセルがKonradの `3fb3bafb` にKalidenの条件付き差分を適用して `d856de9b` を作る。化学の1ノルム最適化は別のセルで実行する。上表のDQI平均と誤り件数は、このノートブックの実行出力 `receipt.json` から得た。 [ノートブックのコードと出力](https://www.kaggle.com/code/goodpjw2008/qcc-past-the-one-norm-kink-lb-33-62699)

## コードで確認した演算

- **JackVD** の原票は導関数による商、半次数Bézout、公開マスクから決める追加の二つの処理を挙げる。Kaggleで該当アーカイブの取得に403、原票記載の生成器コミットに404が返った。処理別のpaid、逆変換の状態、両saltでの誤りは未確認。 [Kaggle資料](https://www.kaggle.com/datasets/jackvd/dqi-dual-moment-decoder) · [アーカイブと生成器の識別情報](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/29d75b7663af9016936f713fb84ebec2432950cf/evals/2026-12-03-exp140-jackvd-dqi-lead.json)
- **Matt Liston** の `confluent_ext.py` では、`hoist_block4` が3次多項式を0、1、2、無限遠の4点で扱い、15箇所で評価値を共有する。各箇所の最後の更新はGF(2²⁴)乗算1回で、共通評価の生成と消去に別途費用がかかる。このブロックのピークは888Q。全回路 `3c03fa53` は889Qで、公開比較台帳の誤りゼロ換算費用は313,736,311,904。コードのSHA-256をApache-2.0生成キットのマニフェストと照合した。 [生成器とマニフェスト](https://www.kaggle.com/datasets/mliston/vqcc-milestone-generators-32-30740) · [全回路の台帳](https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-circuits)
- **SomeJoint** の897Q生成器では、`final_decoder/decode.py` が抽出、合成、振幅の規格化、走査、逆変換を接続する。走査の入力には規格化済みの分子が必要であり、分母の零判定を省くには別の境界条件が要る。参加者の失敗原票NR-0122には、24ビット逆元入力が0になり同系統の複数回路で失敗した事例がある。GVQCCの残存例と同じ機構かは未確認。 [SomeJoint生成器](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/tree/29d75b7663af9016936f713fb84ebec2432950cf/src/dqi/pro_q2_897) · [失敗原票](https://www.kaggle.com/code/manwithacat/vqcc-negative-results)
- **manwithacatのHW-31** の19-Toffoli GF(64)逆元は、対象線16本が入口で0と証明できた100箇所で20-Toffoli版を置換した。同一条件の平均削減は99.93 paid。これは `f56b04c7` 系統の結果で、GVQCCの現行全回路に同じ入口があるかは未確認。 [HW-31実装の説明](https://www.kaggle.com/code/manwithacat/vqcc-hedge-wizardry-notebook) · [実測原票](https://www.kaggle.com/datasets/manwithacat/vqcc-hedge-wizardry)

## 既存の実測で判明した接続条件

PR #653のGF(8)逆元の融合は、ロケータ生成後の走査部で327,600から319,410 paidに減った。全回路への接続では、前段の規格化と逆変換を含む費用で比較する。別系統の段を直接移した公開実験NR-0157では、前向きの境界と補助線が一致していても、復路の症候表現が異なった。 [PR #653](https://github.com/corcondor/gvqcc/pull/653) · [移植と反例の台帳](https://www.kaggle.com/code/manwithacat/vqcc-negative-results)

測定で積を消去する際は、測定結果に応じて位相を補償する。Khattarほかの補遺C.3は積の因子が保持されている演算について補償を導出している。GVQCCの測定位置の移送では、後段の補償に加え、測定後に必要な値を復帰させる条件がある。条件を外した24 paid削減版には、公式の反例がある。 [論文の補遺C.3](https://arxiv.org/html/2510.10967v2#A3.SS3) · [GVQCCの反例と原票](MEASUREMENT_TRANSFER.md#公式で発生した復元誤りの再現)

`ecc4edfd` の古典の座標選択部分で、後段から参照されるビットを起点に書き込みの依存関係を逆順に照合した。削除できるのは27命令。内訳は座標選択で25命令、二つの古典処理の末尾で各1命令だった。全回路は248,226,140から248,226,113命令となった。

元回路の公式入力と初期測定seedを固定して、既定saltの先頭2バッチとNotebookの先頭バッチおよび既知の復元誤りを含むバッチをNative KickMixで再生した。1,024ショットで量子出力、公開マスク、生の位相、paidが全件一致した。平均315,800.55566 paid、復元誤り1件、位相誤り0件は両回路で同じ。変更後はメモリ上の全回路で検証した。変更後のKMB本体の保存と、自身のSHA-256による公式両saltは未実施。
