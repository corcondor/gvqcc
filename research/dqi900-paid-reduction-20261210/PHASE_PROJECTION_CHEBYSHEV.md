# 900Q DQIの命令削減と逆平方根の係数表

## 900Q全回路

対照に、公式両saltの保存原票で復元・位相ともに誤り0件だった `56db8889` を使用しました。幅は900Qです。非圧縮KMBのSHA-256と、保存済みの入力・測定seedを照合しました。 [対照の生成・測定記録](PHASE_CONNECTOR_900Q.md)

`7ea8975a` は 250,789,555 命令から 248,226,140 命令へ 2,563,415 命令減りました。内訳は古典比較器の不要なリセット 2,465,134 個、同じ公開マスクの再読み込み 98,280 命令、読み出しを挟まずに上書きされる作業ビットのリセット 1 個です。同じ通常1,024件で900量子線、公開マスク、位相および実行CCX・CCZ・CSWAPが一致しました。平均実行paidは両方 315,827.34179688 です。公式両saltの全入力で復元・位相とも誤り0件でした。 [生成器](source/work/residue900/compact_exact.py) · [測定原票](receipts/classical-compaction-7ea8975a/paired.json)

公開マスクの座標選択を変えた6構成も、同じ1,024件で測定しました。平均paidは親より0.24〜2.90増えました。終盤の隣り合う位相判定では21本の制御線が共通でした。その間には各線を更新する命令が数百個あり、積を保持して再利用できることは確認できませんでした。 [座標選択の原票](receipts/dqi-structure-probes/selected-charts.json) · [制御線の追跡](receipts/dqi-structure-probes/shared-predicates.jsonl)

### 位相判定を縮めた試験

別候補 `cac3daa2` では、復号の後半6箇所にある21・22ビットの零判定に、可逆な変換 `x_i ← x_i XOR x_0` を挿入しました。変換後に残りの座標がすべて0である条件は、入力が全0または全1のときに成立します。元の零判定との位相差は全1の入力だけで発生します。末尾で同じXORを適用して座標を復元します。測定結果で補正する各積の位相をBoolean多項式として検査し、Lean 4.35.0では変換、差分の条件、逆変換を証明しました。 [生成器](source/work/residue900/project_tail.py) · [Lean](source/work/residue900/LongDistanceProjection.lean) · [Gidney, 2018, 図3](https://doi.org/10.22331/q-2018-06-18-74)

同一の通常1,024件では平均paidが 315,827.34179688 から 315,825.18750000 へ 2.15429688 減りました。1ショット平均の差は CCX -4.375000、CCZ +2.220703、CSWAP 0 です。両saltで復元誤りが各1件あり、同じ入力・測定seedの親でも再現しました。ノートブックの追加位相誤り1件は親で再現しませんでした。反復係数を含む公式費用が両saltで増えたため、この射影は採用候補から外します。 [同一入力・測定seedの原票](receipts/projected-phase-cac3daa2/paired.json) · [公式反例の親子原票](receipts/projected-phase-cac3daa2/official-error-pairs.json)

### 各回路のSHA-256で行った公式検証

各行は102,400件です。KickMix形式のKMBをC++の比較器融合ランタイムで実行し、公式検証器の入力分布・seed生成・判定・費用計算を使いました。回路のSHA-256によって入力が変わるため、方式によるpaid差の比較には上記の同一入力・測定seedの結果を使用します。 [対照](receipts/phase-connector-56db8889/official.json) · [古典命令削減版](receipts/classical-compaction-7ea8975a/official.json) · [位相射影版](receipts/projected-phase-cac3daa2/official.json)

| 回路 | salt | 公式判定 | 平均paid | 復元誤り | 位相誤り |
| --- | --- | --- | ---: | ---: | ---: |
| `56db8889` | 既定 | PASS | 315,838.64 | 0 | 0 |
| `56db8889` | `notebook-verification` | PASS | 315,838.49 | 0 | 0 |
| `7ea8975a` | 既定 | PASS | 315,835.80 | 0 | 0 |
| `7ea8975a` | `notebook-verification` | PASS | 315,836.42 | 0 | 0 |
| `cac3daa2` | 既定 | PASS | 315,837.76 | 1 | 0 |
| `cac3daa2` | `notebook-verification` | PASS | 315,837.70 | 1 | 1 |

### 再現方法

準備する親は `56db88890d55bfd41f303a8e9e6c1911374fa308c4cec6508ee7daa40af2234b` のKMBです。 [親KMBの再現手順](PHASE_CONNECTOR_900Q.md)

```powershell
python apply_compaction.py GVQCC_900Q_56db8889.kmb.zst GVQCC_900Q_7ea8975a_rebuild.json GVQCC_900Q_7ea8975a.kmb.zst
python apply_delta.py GVQCC_900Q_56db8889.kmb.zst GVQCC_900Q_cac3daa2_phase_projection_delta.zip GVQCC_900Q_cac3daa2.kmb.zst
```

両方式で親と復元先の非圧縮SHA-256を照合しました。 [古典命令削減の適用スクリプト](source/work/residue900/apply_compaction.py) · [削除位置データ](deltas/GVQCC_900Q_7ea8975a_rebuild.json) · [位相判定の復元差分](deltas/GVQCC_900Q_cac3daa2_phase_projection_delta.zip) · [ライセンス](source/work/dqi-315072/LICENSE.txt) · [原作者 Syed Asad Ali の NOTICE](source/work/dqi-315072/NOTICE)

## 36Q逆平方根の係数読み出し

正規化した仮数を `m`、区間の中心を `c`、半幅を `h` とし、`u=(m-c)/h` と置きます。`|u|≤1` でチェビシェフ多項式は絶対値1以下です。4次項の `u^4` を `u²−1/8` に置き換えると残差は `T₄(u)/8` になります。5次項の `u^5` も `5u³/4−5u/16` に置き換え、残差を `T₅(u)/16` に抑えます。残りは3次以下なので既存のHorner法に組み込めます。区分多項式評価と可逆乗算の構成は既存研究を参照しました。 [Häner・Roetteler・Svore, 2018, §§II–III](https://arxiv.org/abs/1805.12445) · [PR #132](https://github.com/corcondor/gvqcc/pull/132) · [PR #146](https://github.com/corcondor/gvqcc/pull/146)

丸めを含む整数計算を、公式検証器の目標位相と許容誤差に全3,133,452入力で照合しました。係数表の行は区間と指数の偶奇で決まります。36Qの読み出し回路では、10ビット以下の係数の断片を順に扱い、複数の出力ビットで同じ積を共有します。保管した係数を消去するときは測定し、その結果と係数ビットの内積を位相に加えて補正します。最大次数の積はCZ位相として処理できるため、係数をもう一度読み込む場合よりCCXが少なくなります。Native KickMixで全アドレスを2種の測定seedで処理し、量子線と位相を照合しました。 [全入力の整数照合](receipts/invsqrt-chebyshev/numerical.json) · [実KMBの検証原票](receipts/invsqrt-chebyshev/native.json) · [係数読み出しと消去のKMB](receipts/invsqrt-chebyshev/lookup-circuits.zip)

| 近似 | 係数表の行数 | 最大誤差／許容誤差 | 超過入力 | 読み出しCCX | 消去CCX | 実KMBで照合した件数 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| テイラー32区間・3次、7／13／16ビットの積 | 64 | 93.87% | 0 | 446 | 214 | 20,480 |
| チェビシェフ補正16区間・3次、11／16／17ビットの積 | 32 | 77.04% | 0 | 216 | 97 | 10,240 |

出力位相を34ビットにすると、この丸め手順の32区間テイラーには 2 件の超過が出ました。32区間のチェビシェフ補正では同じ34ビットで超過0件でした。16区間版の位相36ビットの残余誤差から算出した回転合成費用の目安は約 228.80 Toffoli相当です。36Qの親の1,432.25 paidを基準にして、係数の読み出しと消去を各一巡とすると、正規化・積和・その他の逆計算に使える費用は約 890.45 paidです。全回路での実測は残っています。 [整数検証コード](source/work/residue900/invsqrt_chebyshev.py) · [読み出し回路生成器](source/work/residue900/invsqrt_coefficient_kmb.py) · [36Q親の原票](https://github.com/corcondor/gvqcc/pull/679)
