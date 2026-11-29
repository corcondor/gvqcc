# 並行セッションの進行中の枝から追加取得した結果

**PR番号だけの追跡では不足していました。元の基準枝がe8bd03から20コミット進み、低重みの復元失敗と情報保持の物理境界について新しい診断が公開されていました。** 追加の118ファイル・40件のCI記録を `3af04472b5f3ad3791cc39f09e17670198cbbc8c` に固定して取得しました。基準コミット自体はe8bd03のままです。[取得原票](evidence/parallel-v110/summary.json)、[元コミット](https://github.com/corcondor/gvqcc/commit/3af04472b5f3ad3791cc39f09e17670198cbbc8c)

## 基準とソースを固定し直した結果

元の `research/dqi-v110-phase-witness-repair-20261128` は別セッションの診断追加によって先へ進んでいました。PR #387の比較先を、新設した `research/e8bd03-fixed-base-20261129` へ変更しました。この枝の先端は指定されたe8bd03そのものです。既存枝を巻き戻したり変更したりしていません。[固定基準](https://github.com/corcondor/gvqcc/commit/e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43)

#385の再生成ソースも `9a2dd9141fbd4bd501e4f368b7a15261df980fab` から取得し、元の15テキストファイルをSHA-256で照合しました。先に取得した#381由来の53ファイルと合わせ、再生成コードの不足は解消しています。#385の24ビット生成器は、固定e8bd03のスクリプトで導出したものと、衝突上界の古いコメントを除いてテキスト一致しました。コードの実際の幅は24です。原ソースを [../pr385_reproduction/](../pr385_reproduction/) に保存し、古い2⁻³²というコメントを保証として使用しません。[#385受け渡し](https://github.com/corcondor/gvqcc/commit/9a2dd9141fbd4bd501e4f368b7a15261df980fab)、[今回の照合原票](reproduction_source_receipt.json)

採用版の圧縮KMBの存在と、圧縮SHA `261dd433f2ae7f6ee34f9c9e2dba6cb177ce8d27dbcfa802e4a5305d9138847a`・展開SHA `429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0` は受け渡し元で再確認されています。このPCへのバイト列の取得は未完了です。生成コードを取得したことと、全KMBを再生成して照合したことを区別します。[受け渡し元の原記録](../pr385_reproduction/GIT_HANDOFF.md)

## 同じ2048件での採用版との比較が追加された

並行枝は、公式ソースの入力生成・seed 20261129・256件ずつ計2048件のnative KickMix結果を公開しています。以下はその原票の報告値です。このPCで全KMBを再実行した値ではありません。[reset_safe_pair/paired_2048.json](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/reset_safe_pair/paired_2048.json)、[Exact30の同一入力比較](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/routed_toeplitz_phase/README.md)

| 回路 | 2048件の平均paid | 値・位相・マスクのエラー |
|---|---:|---:|
| 採用Gray128 | 316088.3212890625 | 0 |
| #385 Exact30 | 316097.6884765625 | 0 |

#385は同じ2048入力でも採用版より平均9.3671875 paid多い報告です。回路ハッシュをseedに使う既定実行や、別のC++乱数による通常512件とは分けます。並行枝の採用版へのRESET保持圧縮は27984命令減ですが、paidは同じです。単線・二線の積再利用も、調べた全生存線の線形結合による再利用も、その有界な抽象モデルでは候補なしと報告しています。新しいテンソル分解の不可能性を示す結果ではありません。[並行枝の適用条件と原票](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/reset_safe_pair/README.md)

## 「dense144」の失敗を密な入力だと思い込まない

元fixtureの名称はdense144ですが、並行枝の独立な復号と全70語の再構成では、68復元失敗は重み1〜17の各4入力に対応しています。さらに各重み64件の新規入力をnative実行し、重み1〜17の1088件すべてに値エラー、重み18〜25の512件には値エラーなしという報告です。これは有限パネルの観察です。あらゆる低重み入力が失敗するという証明や、高重みの失敗がないという保証ではありません。[原典README](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/weight_stratified_guard/README.md)

新しい重み17の128件では、破損残差の先頭4語の二元線形包は48次元です。固定した4次漸化式 `rho[i+4] = 120*rho[i+2] + 480*rho[i]` は確認されていますが、24ビットの単一ghostだけを保持しても、この残差を表し切れません。重み15の別パネルでは、最終出力から真の入力をアフィンに読み出すための不足は96方向です。840出力量子線と60本の追加線だけで同時に読む方式には収まりません。非線形な経路変更、条件付き測定、順次復帰を禁止する下界ではありません。[LIVE_RANK.md](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/weight_stratified_guard/LIVE_RANK.md)

## 最初の区間は情報の消去ではなく非線形な座標への移動

#385の命令777600000〜777725000は124769 CXと231 CCXだけです。測定とRESETはありません。並行枝は実物のこの区間とその逆を1024個の任意900ビット入力でKickMix実行し、不一致0としています。アフィンな読出しの48方向が24方向になることを、情報そのものの消失と同一視できません。[LOSS_WINDOWS.md](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/weight_stratified_guard/LOSS_WINDOWS.md)、[first_window.json](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/weight_stratified_guard/first_window.json)

次の778225000〜778350000には300 RESETと386 HMRが含まれます。ただし、どのRESETが原因かは特定されていません。幾つかの中間点では既存900本のアフィン観測がすでに階数900を持ち、48個の保存座標を加えると階数948です。665 CXの零paidな保存部品を追加するだけでは、全既存観測を保った900Q修復になりません。必要なのは、生存する情報と位相負債の経路を演算自体と一緒に組み替えることです。これは次の設計方針であり、修復完了の報告ではありません。[同原典](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/weight_stratified_guard/LOSS_WINDOWS.md)

## 取り込んで独立再実行した部品

並行枝は今回の#387を基に、同じ17語の位相観測を共有する線形形式でまとめています。入力を一時的に座標変換し、差分だけをCXで更新して最後に戻す構成です。paidは0のまま、命令数が298180から15883へ減ります。私有測定結果が観測されず、条件も一致するという前提で元と同じ乱数消費を残す構成は、次の観測可能なHMRも同じseedで一致します。これは測定回数だけを合わせれば任意の全回路に接続できる、という主張ではありません。[元実装と制約](https://github.com/corcondor/gvqcc/blob/3af04472b5f3ad3791cc39f09e17670198cbbc8c/research/dqi_v110_phase_witness_repair/routed_toeplitz_phase/README.md)

今回は元ソースを固定ZIPから展開し、17語位相回路の512入力・3乱数種、次の観測可能なHMR、665-CX保存部品の900基底と逆、独立した有限体の修復恒等式を再実行しました。いずれも検査は通っています。加えて7ファイル・41宣言のLean厳格検査も通りました。全KMBが必要な物理追跡や全入力パネルの試行は、今回の再実行には含めていません。[再実行コード](verify_parallel_components.py)、[native原票](parallel_native_receipt.json)、[Lean原票](parallel_lean_receipt.json)

その上で、15883命令の構成をこのブランチの [routed_phase.py](routed_phase.py) として取り込み、既存のToeplitz生成器の `mode='routed'` に接続しました。共通の値・位相・古典線検査も全12実行へ拡張しています。後続HMRをそろえる構成も [routed_phase_coin_compatible.py](routed_phase_coin_compatible.py) として接続し、独立した有限体参照値と比較しています。[共通検査](toeplitz_pipeline_receipt.json)、[測定乱数を含む検査](routed_phase_receipt.json)

e8bd03・採用版・#385を同じ実物と入力で比較すること、24ビット判定の保証回復、900Q以内の全復号器への接続、低重みの値と位相の修復は未完了です。公式スコアの更新はありません。
