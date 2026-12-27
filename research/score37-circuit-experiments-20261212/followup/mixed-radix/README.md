# InvSqrtの混合基数と桁ごとの打ち切り探索

[#685](https://github.com/corcondor/gvqcc/pull/685)の全域34Q版から、一次係数の基数列 \(r_i\in\{2,3\}\) と打ち切る桁を変えた。各配置でチェビシェフ補正付きの整数係数を全3,133,452入力上で再探索し、読み出しから位相付与、測定補正、入力と補助線の復元まで同じKMBにした。元の配列と係数を与えたときは、親KMBのSHA-256まで一致した。 [固定した親の実行条件](receipts/parent-experiment.json)

| 全域34Q回路 | 実効基数 | 任意角回転 | 平均paid | 公式費用 | 実回路の検証 |
| --- | ---: | ---: | ---: | ---: | --- |
| #685の二進6桁→三進7桁 | 2.4880 | 809 | 3,485 | 333,747.51 | 両salt、各200,540,928ショット |
| 配列を変えた[最良版](tapes/best.kmb) | 2.4880 | 809 | 3,482 | **333,102.59** | 両salt、各200,540,928ショット |
| [三進比率75%の版](tapes/near-e.kmb) | 2.7108 | 795 | 3,547 | 333,144.40 | 全入力各1ショット、独立位相検査 |

最良版は下位から `2222322333333`。一次項の係数選択と回転余裕が変わり、公式費用が644.92（0.1932%）下がった。最小余裕は \(2.99026336\times10^{-12}\) turns で、独立検査では1,765組の測定補正を全入力で照合した。 [既定salt](receipts/best.full.default.json) · [notebook](receipts/best.full.notebook.json) · [独立検査](receipts/best.audit.json)

三進比率75%は、添付資料の \(p=(1-\log 2)/(\log 3-\log 2)\simeq0.75679\) に近い。採用候補の配列は `322332333333` で、最下位の打ち切りを1桁増やした。#685から14回転減る一方、最小余裕は \(2.21328061\times10^{-12}\) turns で、有料ゲートは62増えた。同じ配列でその1桁を残すと796回転、費用333,418.61だった。 [全入力の公式原票](receipts/near-e.one.json) · [独立検査](receipts/near-e.audit.json)

### 探索範囲

- 基数の配置と一律の打ち切りを62条件、共通一次係数32,768を先に位相へ加える方式を72条件、桁ごとの打ち切りを46条件で数値探索した。二値しか使わない三進桁を二進のフラグへ寄せる枝も実装した。共通一次係数を使った2案の独立検査では、低い方の費用が337,094.83だった。 [基数配置](receipts/radix-layouts.search.json) · [共通一次係数](receipts/common-offset.search.json) · [桁ごとの打ち切り](receipts/per-digit-cutoffs.search.json) · [共通一次係数の監査](receipts/common-offset-best.audit.json)
- 全三進版の初回は切片が30ビットを超え、x=4で位相誤りを検出した。係数探索にも30ビットの制約を入れて再生成すると、全入力で位相は許容内に収まり、復元誤りも0だった。785回転、3,609 paidで、独立評価の費用は338,349.57だった。 [再生成後の原票](receipts/all-ternary.audit.json)

### 36Q版への選択木

受理済みの36Q、33回転版 `b0be5e29` の公式費用は60,091.76303。最小の2回転を1回にまとめる選択では、全入力について、0と角度和のどちらを選んでも許容内が2,468,825件、0のみが343,001件、角度和のみが321,626件だった。両方が許容外となる入力は0件だった。 [基準と制約](../accepted-baseline.json) · [全入力の原票](selector32/selector-domain.json)

回転直前の量子線から159個の選択条件を調べ、7案で32回転の角度を再最適化した。最良の枝は `q20=1, q31=0`。2 CCXで判定の生成と復元を行う実KMBを作り、全入力をNative KickMixで検査した。入力と補助線の復元は全件成功。位相の許容超過は88件（正42、負46）、最悪106.2678%だった。競技スコアを更新できる候補は得られなかった。 [探索原票](selector32/selector-tree-search.json) · [実KMBの全入力原票](selector32/selector32.native.json)

### 再生成

生成時の依存ファイルは [#685の固定コミット](https://github.com/corcondor/gvqcc/tree/022a543c26f5da827ebf2f5f93dbb95e7c758d90/research/invsqrt-streamed-phase-20261212) の `oracle.py`、`selectors_inv.py`、`narrow/narrow.py`、`narrow/faster.py`、`narrow/short.py`。後ろ3本は `source/` からも読める場所に置くか、`PYTHONPATH` に `narrow/` と親ディレクトリを加える。KickMix 1.0.0を使用する。

```sh
g++ -std=c++17 -O3 source/mixed_fit.cpp -o mixed-fit
GVQCC_MIXED_RADICES=2222322333333 ./mixed-fit 30 18 10 38 40 40 2 3 3 3 > best.json
python source/mixed_radix.py 2222322333333 best.json best.kmb
GVQCC_MIXED_RADICES=322332333333 GVQCC_MIXED_SKIP=12,10,9,8,6,5,4,2,1,0,0,0 ./mixed-fit 30 18 10 38 40 40 2 3 3 3 > near-e.json
python source/mixed_radix.py 322332333333 near-e.json near-e.kmb --skips 12,10,9,8,6,5,4,2,1,0,0,0 --compress-digits
python OFFICIAL/verify_submission_invsqrt.py best.kmb --batch-size 2044 --shots-per-x 64 --salt ''
python OFFICIAL/verify_submission_invsqrt.py best.kmb --batch-size 2044 --shots-per-x 64 --salt notebook
```

32回転版は、固定した親KMBから `python selector32/emit_selector_tree.py PARENT.kmb selector32 rejected32.kmb` で再生成できる。 [生成物のSHA-256台帳](manifest.json)
