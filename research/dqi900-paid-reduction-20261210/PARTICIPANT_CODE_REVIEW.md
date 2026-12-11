# 900Q DQIと参加者の公開実装の比較

## 生成器の差分から得た復元とpaidの手掛かり

### 復元時の零割とレジスタ交換

QV2の逆変換では $D_{new}=qN_{old}+P D_{old}$ から、$q(\alpha)=0$ を使って $P(\alpha)=D_{new}(\alpha)/D_{old}(\alpha)$ を戻す。分母が0になる場合、商の計算だけではそのヘッドの正しい値を取得できない。公開コードの `head_ripple` は後段に残したヘッドの値を、隣のヘッドが零かどうかで元の位置へ移す。位相用の測定記録は、正しい座標に戻ったヘッドか、後段で再び使う同じ零判定で補償している。 [公開コードの逆変換](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/src/dqi/qv2_m4/kit/repo/tools/dqi_pair_v12/confluent_ext.py#L818) · [ヘッド交換と零判定](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/src/dqi/qv2_m4/kit/repo/tools/dqi_pair_v12/confluent_ext.py#L859) · [後段での位相補償](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/src/dqi/qv2_m4/kit/repo/tools/dqi_pair_v12/confluent_ext.py#L401)

`ecc4edfd` のNotebookで残った82703番と同系統の既知3件を、各々の元の症候・座標で調べた。語モデル `v8_model.py` のSHA-256 `4d11d90f…` は公開QV2の同梱ZIP内のファイルと一致した。4件すべて語モデル上は復元した。82703番と32042番では、スロット31が0で戻すべき値が33に残る。最初の31↔33交換だけ省くと両件の31が戻らなかった。元回路で成功した近傍16件を、それぞれ失敗例と同じ座標で語モデルに入力しても、8件で同じ交換が必要だった。 [固定入力の診断原票](receipts/restoration/v8-head-ripple-model.json) · [元のKMBの公式誤り](RESTORATION.md)

物理本体 `a7aa01c6` を照合すると、直接のCSWAPは共通制御線359を使う108命令にまとまっており、位相走査より手前にあった。公開コードの交換列との物理的な対応は未同定。復元を確かめる際には、同じ入力で復路のヘッド値と位相補償を捕捉し、論理モデルの交換前後と比較する。 [位相走査の入口を調べたコード](source/work/wronskian_phase/normalization_seam.py)

### 実施済みのpaid削減と残る候補

| 版 | 同じ親 `4b572141` からの変更 | 平均paid | 復元 / 位相 |
| --- | --- | ---: | ---: |
| exp-069 | 無変更 | 316,131.222 | 0 / 0 |
| exp-068 | CCZを2箇所簡約 | 316,129.659 | 1 / 0 |
| exp-066 | 上記と零判定8箇所の短縮 | 316,122.957 | 4 / 0 |

公式各102,400件。同じ親を固定したコード差分で、検証入力はそれぞれの出力SHAから生成している。この表では零判定の短縮で増えた反例の個数までは特定できない。 [exp-069原票](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-069/receipts/exp069/result.json) · [exp-068原票](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-068/receipts/exp068/result.json) · [exp-066原票](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-066/receipts/kernel-v5-result.json)

Matt Listonの `14ff3fcb` から `3c03fa53` では、主要なコンパイラ差分は `confluent_ext.py`。現行コードの `STAGE_B` は15ノードで繰り返す分子側の補正を `hoist_block4` に移し、各ノードを `plain_query` にする。共通ブロックはGF(4096)の積13回とGF(2²⁴)の積15回で、コード上の見積もりは片道2,031 paid、往復4,062 paid。残る `plain_query` の費用は別に計上する。現行KMBへの接続では、置換先の前進・復路で同じ補正が重複していることと、HMR補償を同じ述語へ返せることを確かめる。現行回路での削減量は未計測。 [生成器の版間差分](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/src/dqi/qv2_m4/KIT_README.md#L112) · [ノードの分岐](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/src/dqi/qv2_m4/kit/repo/tools/dqi_pair_v12/confluent_ext.py#L445) · [補正共有の実装](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/src/dqi/qv2_m4/kit/repo/tools/dqi_pair_v12/confluent_ext.py#L531)

## Acceleratorerの全ツリーで確認した版と設定

対象コミットは `1ca25c432a5ebd72b7cbeb54d316f97c10f0a453`。追跡中の1,521ファイルと、同梱の2 ZIPに収録された509ファイルを読み込み、Gitオブジェクト、SHA-256、ファイル形式、実験・回路の識別子を照合した。設定22ファイル、実験記録、原票、生成コード、論文ノート、削除台帳を確認範囲に含めた。 [対象ツリー](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/tree/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453)

### JackVDの版を特定できる記録

| 記録 | 幅 | DQI費用 | 内容 |
| --- | ---: | ---: | --- |
| exp-140 / exp-149 | 899Q | 301,529,172,644 | 同じ `710960df`。導関数による商と公開マスクを使う二段の処理。既定saltの平均313,186.64 paid、復元・位相0件 |
| exp-152 の全70モーメント版 | 953Q | 414,662,404,877 | 原票に幅と費用の記載あり |
| exp-152 の paired 版 | 899Q | 768,739,911,446 | 原票に幅と費用の記載あり |

`exp-152` の原票には回路SHAの記載がなく、ここでは費用と記述で区別した。 [exp-140原票](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/evals/2026-12-03-exp140-jackvd-dqi-lead.json) · [exp-149原票](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/evals/2026-12-03-exp149-jackvd-refresh.json) · [exp-152原票](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/evals/2026-12-03-exp152-current-screen.json)

`cleanup/` にはJackVDの**19種類の圧縮アーカイブ**の名前・サイズ・SHA-256が残る。例えば `dqi-c19-shared-norms-and-series.tar.xz`、`dqi-c32-chart-and-mask-receiver.tar.xz`、`dqi-forney-history-and-schur-poles.tar.xz`、`dqi-pivot-return-and-packed-divsteps.tar.xz` がある。別の台帳は、旧アーカイブの展開先にあった `c19_batched_source.zip`、`c19_paired_source.zip`、`cold_source.zip` も記録していた。これは配布物の来歴を確認する手掛かりで、ZIP本体とそのソースの内容は未取得。 [19アーカイブの台帳](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/cleanup/2026-12-03-artifact-prune-manifest.json) · [展開済みソースZIPの台帳](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/cleanup/2026-12-06-workspace-prune-manifest.json#L216)

### 周辺の実験と再現を支える設定

- `exp-155` は公開ノートを横断し、Alex Chilton版が `exp-154` と18メンバーすべて同一であることを照合した。`exp-156` はArsenの `6faebf1c` を試した実験で、DQI費用305,032,539,778、復元・位相0件。Arsenの公開コードでは24ビットの零判定をさらに1段切り、コピーを測定した8箇所の位相補償を修正している。 [exp-155](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-155/README.md) · [exp-156](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-156/README.md) · [Arsenのコードと原票](https://www.kaggle.com/code/arsen123/qcc-public-frontier-full-independent-audit)
- Dianaの生成器 `v156` は `exp-101`。890Q、Native 4,096件で平均359,300.734 paid、復元・位相0件。`exp-152` の再構築試行は指定の入力ZIP3個が揃わず生成前に終了した。Rithvikの `exp-102` では独立した2出力をソースから再構築でき、良い方は890Q・327,945.97 paid・公式102,400件で復元・位相0件だった。 [exp-101](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-101/README.md) · [exp-152](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-152/README.md) · [exp-102](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-102/README.md)
- 算術の接続では `exp-162` が直接Bézoutの写像を両モード各300件で検査した。ある別のFMA実験では、位相走査に渡す分子にロケータ導関数の逆元が必要で、低ランクの行を直接接続すると位相が一致しなかった。直接Bézoutの写像と全回路の原価には検証範囲の差がある。 [exp-162](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/experiments/exp-162/README.md) · [FMAの境界式](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/literature/papers/lit-fma-dqi-residue.md)
- `.claude` は調査、実装、査読、提出を担当別に定義する。実験規約は仮説・親回路・計測条件を記録し、生成物のSHAと検証ログを残す。設定の `PostToolUse` は `scripts/build_index.py` を呼び、実験・Kaggle・論文の索引を更新する。査読規約は既存原票から確認し、再実行する場合は理由を記録する。比較では、SHAが載っている版をそのSHAで同定し、残りは原票の幅と費用を記録した。 [Claude設定](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/.claude/settings.json) · [実験規約](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/.claude/skills/experiment-protocol/SKILL.md) · [査読規約](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/.claude/skills/critique-checklist/SKILL.md) · [索引生成コード](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/1ca25c432a5ebd72b7cbeb54d316f97c10f0a453/scripts/build_index.py)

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
