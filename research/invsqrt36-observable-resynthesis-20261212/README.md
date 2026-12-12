# InvSqrt 36Qの加算器、測定位相、条件付き交換の探索

回路の制作者は **Syed Asad Ali** です。[帰属とライセンス](../invsqrt36-suffix-carry-20261212/NOTICE)

**1,400 paid未満の回路は得られませんでした。** 比較基準は `8c5169ac` の [joined_merged36.kmb](../invsqrt36-suffix-carry-20261212/joined_merged36.kmb) です。SHA-256は `64a11e7c7a6a66aae1269f7c672072a0f3c2e1b596d9c76fbbfb90a9c90e7533`。実ファイルを読み直し、36Q、一般角33、期待CCX 1,347.6875、CCZ 24.875、CSWAP 54、合計1,426.5625 paidを二分決定図で再集計しました。今の合成精度と期待T 5.5での費用は59,896.01846。1,400 paidちょうどでは58,939.76846です。新しいVerifier原票はありません。[再集計](receipts/baseline.json) · [基準回路のdefault原票](../invsqrt36-suffix-carry-20261212/receipts/default64.json) · [notebook原票](../invsqrt36-suffix-carry-20261212/receipts/notebook64.json)

以下の命令番号は、基準KMBをKickMixで文字列化し、先頭の宣言23行を除いた0始まりです。区間の右端は含みません。

## 1,400 paidまでの費用の差

今回選んだ互いに重ならない6区間で、親の期待paidは合計73.75でした。末尾3加算行とCSWAPを含む4区間では、入口・出口の量子線の値が全3,133,452入力で、それ以前の測定結果に依存しないことを記号検証しました。出口で増える非線形方向は計52です。各CCX・CSWAPが作る方向は高々1本なので、各測定枝のデータ積数はこの下限を満たします。b1403は補正1.5 paidを全額削れるように緩めました。

| 対象 | 現行の期待paid | 費用の下限 | 削減の上限 |
|---|---:|---:|---:|
| 末尾3加算行 | 13.25 | 8 | 5.25 |
| b1403の補正枝 | 1.50 | 0 | 1.50 |
| CSWAPを含む4区間 | 59 | 44 | 15 |
| 合計 | 73.75 | 52 | 21.75 |

各出口を維持し、他の区間をそのまま使う条件では、補正や再計算の価格を緩めても全体で **1,404.8125 paid以上**です。今回の6区間の変更だけで1,400を切るには4.8125 paidを超える差が残るため、固定した境界をまたぐか、この6区間の外でも削減が必要です。[全域の階数・費用原票](receipts/baseline.json)

## 末尾3加算行の生存期間

`[18961,19206)` は期待13.25 paidです。旧公開版の11積案をこの区間に置き、固定した11式のほかに、区間外から持ち込んだ量子線と区間後の測定位相補正も許しました。比較では測定結果をすべて0に固定した18,644入力を使用しました。当該11式が作る局所出力はこの集合で親と一致しました。全入力の論理式の検査は元の研究にあります。[元の11積案](https://github.com/corcondor/gvqcc/blob/cc1b618933a6fd2e7b3d55751229c6e970cc0b7f/research/invsqrt36-suffix-rows-20261212/pair/TRIPLE.md) · [今回の原票](receipts/carry_lifetimes.json)

定数を含め、入口の全線と11積からの生成値を張る空間を $B$、出口の全線を張る空間を $Y$ とします。$\dim B=38$、$\dim Y=27$ でした。全方向を同時に保持するなら37本のアフィン座標が要り、36本に詰めるには途中で少なくとも1方向を解放する必要があります。

後段では、CCXまたはCSWAPを含む無条件の命令もしくは条件ブロックを出たところを調べました。そこで使えるZ・CZの符号を張る判定集合上の空間を $F$、$U$ の高々 $d$ 次の積の線形包を $D_d(U)$ とします。固定したデータ式を使い、全方向を生成した後から遡って消去を調べる緩和は

$$
U_0=Y,\qquad U_{j+1}=B\cap\bigl(F+D_d(U_j)\bigr)
$$

です。$d=2$ では $27\to28\to29$ で止まり、借りた外部の量子線と後段補正を含めても閉包は増えませんでした。$d=3$ の全単項式を同時に許しても31です。この閉包の下で11積をそのまま配置する案には、途中の算術で生きている関数を変えるか、閉包に含まれない補正を作る必要があります。測定を挟んだ回路全体の下限や、有料補正を含む最小費用は示していません。

## b1403のマスク付き補正

b1403で測るq23は

$$
f=(1+q_6)(1+q_5)(1+q_{10})q_{26}(1+q_{24})
$$

です。現行の補正枝はCCX 2個とCCZ 1個を含み、期待1.5 paid。全3,133,452入力で、測定結果に依存せず $f=1$ が91,894入力です。

$f=1$ の行でゼロとなる全生存線のアフィン式を、後段の切断点ごとに消去法で求めました。この空間から選んだ $u,v$ に対して $M=(1+u)(1+v)$ とし、残りの式 $K$ にはマスク内だけで $M K=f$ を課しました。従来の5制御の固定部分空間を使う探索を時間方向にも広げています。35切断点で見つけた2,026組の候補のうち、標本で空き線を持つ1,494組は、$K$ を任意の二次式に緩めても連立方程式が矛盾しました。マスク空間が6次元を超える3切断点では基底と2基底の和から選びました。[マスク探索](receipts/mask_factor.json)

マスクと因子の形式を置かず、後段で使えるZ・CZを直接合算する検査も行いました。17,704入力の単一履歴で449切断点から得た空間の階数は11,706。$f$ はこの空間に含まれませんでした。測定位置の変更、複数マスクを使う補正、後続算術の変更にはこの結果を適用できません。[時間をまたぐ符号の検査](receipts/deferred_mask.json)

## 54個のCSWAP

一つずつの置換に加え、データ出口だけを固定し、入出力のアフィン座標変換と任意個の作業線を許す緩和を使いました。現在のゲート列から、出口の各評価列 $Y$ を入口のアフィン空間 $U$ で剰余し、$r=\dim((Y+U)/U)$ を取ります。$r$ 積で実現するには、各積が独立な方向を一つずつ追加し、最初の積から全ての方向が $Y+U$ に含まれる必要があります。

そこで $Y+U$ の各非零剰余 $f$ に対し、$f=L+AB$ を判定しました。まず二次式全体を解き、解があれば、得られた交代行列の階数を2以下にできるか検査しました。階数2以下の交代行列は $uv^\top+vu^\top$ に書けるので、Z3では全ての二次係数をこの形に制約しています。第1積が存在する場合は、それで増えた評価列を後続の因子に加えて、残りの剰余について同じ検査を行いました。元の入口線と作った列は全て保持できると仮定しました。宣言した時間内に未解決となった分岐を下限に数えていません。

| 固定した出口 | 親のpaid | データを生成する積数の下限 |
|---|---:|---:|
| 末尾の3スワップ区間2か所 | 各3 | 各3 |
| 末尾の5スワップ区間6か所 | 各5 | 各5 |
| 早い14スワップ全体 `[639,716)` | 14 | 9 |
| 中央の前半 `[7431,7437)` | 6 | 6 |
| 中央の後半 `[8298,8314)` | 11 | 11 |
| 末尾全体 `[19338,19522)` | 28 | 18 |

3スワップ区間では第1積が存在しません。5スワップ区間のうち2か所は第1積が存在せず、4か所は第1積で許される剰余に続く経路が途中で全て閉じました。表の値は選んだ出口を固定した下限であり、重複する区間を足し上げることはできません。[8区間の証明計算](receipts/swap_schedule_bound.json) · [長い窓の原票](receipts/exit_span.json)

中央の同じ6組は、順方向と逆方向をペアにして省く全63通りも調べました。4,346入力の固定履歴で、63通りすべてが一般角の制御値と出口データの両方を変えました。出口のアフィン変換で復元できた形もありません。旧#180の36本への移植可否も確認しました。#180は実測約1,404.625 paid、一般角33、37Q、費用60,865.16です。この回路には中央の12個のCSWAPがありません。8,439入力の固定履歴では全線のアフィン階数が37に達する区間が292あり、中央の一般角区間にも現れました。既存回路をアフィン座標で詰める方法では、この区間に37本が必要です。[中央の往復](receipts/swap_roundtrip.json) · [幅の原票](receipts/donor180_width.json) · [#180のVerifier原票](https://github.com/corcondor/gvqcc/blob/08d01e2c18365000dec61e3403f5342452c69855/research/claude-chem3271-20261127/verification/invsqrt_C1_official.json)

## 再現

Python 3.12、NumPy、KickMix 1.0.0、Z3 4.15.3を使用。親KMBと既存の検証コードは上位の研究ディレクトリから参照します。アサーションを有効にして実行します。Z3の時間超過が発生した判定は未解決として扱います。

```sh
python baseline.py --receipt receipts/baseline.json
python carry_lifetimes.py --cubic --receipt receipts/carry_lifetimes.json
python deferred_mask.py --inputs 17500 --histories 1 --receipt receipts/deferred_mask.json
python mask_factor.py --cuts 35 --stride 2 --inputs 8000 --receipt receipts/mask_factor.json
python exit_span.py --receipt receipts/exit_span.json
python first_product_bound.py --extend --sat-ms 2100 --receipt receipts/swap_schedule_bound.json
python swap_roundtrip.py --receipt receipts/swap_roundtrip.json
```

より小さい置換の棄却も再現できます。候補が残ったときは全入力と記号化した測定結果で量子線または位相の差を調べます。

```sh
python affine_screen.py --inputs 2048 --histories 18 --receipt receipts/affine.json
python affine_screen.py --measure --inputs 12000 --histories 10 --receipt receipts/measure.json
python branch_screen.py --inputs 3800 --histories 28 --receipt receipts/branch_screen.json
python phase_shifts.py --inputs 4200 --histories 12 --horizon 14 --receipt receipts/phase_shifts.json
python phase_shifts.py --inside --inputs 4000 --histories 18 --horizon 20 --max-terms 14 --receipt receipts/phase_shifts_inside.json
python exit_span.py --all-data --size 2,3,4 --receipt receipts/all_exit_span.json
python controlled_linear.py --size 2,3,4 --receipt receipts/controlled_linear.json
python controlled_linear.py --size 2,3,4 --extra-columns --receipt receipts/controlled_live.json
python controlled_linear.py --size 3 --start 19338 --completion --sat-ms 700 --receipt receipts/cswap_rank2.json
python controlled_linear.py --size 5,6,7 --start 19420 --completion --receipt receipts/cswap_chains.json
python first_product_bound.py --sat-ms 1700 --receipt receipts/first_product_bound.json
```

#180は[固定コミットのZIP](https://github.com/corcondor/gvqcc/blob/08d01e2c18365000dec61e3403f5342452c69855/research/claude-chem3271-20261127/invsqrt_C1.zip)内の `invsqrt.kmb` を渡します。SHA-256はスクリプトが照合します。

```sh
python donor_lifetime.py /path/to/invsqrt.kmb --receipt receipts/donor180_width.json
```
