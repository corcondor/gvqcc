# InvSqrt の q9 退避と第14加算器

親は `d0c252594148be46f33e7a9a1935e4bac9093787` の [csa_selector36.kmb](../invsqrt36-cross-boundary-20261212/csa_selector36.kmb)。試作は全KMBで等価性を確認した。費用が増えたため競技版への採用を見送った。原回路の制作者は Syed Asad Ali。帰属と Apache-2.0 の条件を継承する。[NOTICE](../invsqrt36-free-intermediates-20261212/NOTICE) · [ライセンス](../invsqrt36-free-intermediates-20261212/LICENSE.txt)

| 指標 | 親 | q9 試作 |
|---|---:|---:|
| 量子線 | 36 | 36 |
| 一般角回転 | 33 | 33 |
| 期待CCX | 1,346.6875 | 1,388.9375 |
| 期待CCZ | 24.25 | 24.25 |
| CSWAP | 54 | 54 |
| 期待paid | 1,424.9375 | 1,467.1875 |
| 回転合成込み期待費用 | 59,837.51846 | 61,358.51846 |
| 反応深さ | 1,377 | 1,368 |

期待paidの差は `−9.75 + 52 = +42.25`。純減1 paidを満たすには追加費用が8.75以下である必要がある。全3,133,452入力と任意の測定履歴で親との局所等価性を検査した。出口の全36線、測定位相、以降で参照される古典ビット、角度表が一致した。Native KickMixの768件で入力復元・補助線・位相の不一致は各0。公開Verifierの両saltは親の既存原票のみ。[全KMB](q9_joint36.kmb) · [費用・記号検証](receipts/q9_joint36.json) · [Native原票](receipts/native_local.json) · [親の検証原票](../invsqrt36-cross-boundary-20261212/receipts)

## 退避と合流

命令番号は親KMBから宣言を除いた0始まり。9235で `q9` をHMRし、測定結果を $m$ とする。最初の13行ではこの空き線に一時積を移し、後段の条件付き再計算をCXに置き換える。各行で0.75 paid、合計9.75 paidを削減した。11016の時点で `q9` は空で、ほかの35線と後段の古典ビットは親と一致する。親との差は符号 $(-1)^{m f(x)}$ のみ。ここで $f$ は退避前の `q9`。[ゲート列](loan13.ops) · [検証原票](receipts/loan13.json)

第14行の入口11034で、$A$ は下位から `q35,q16,q34,q21,q18,q1,q27` の7ビット整数、$b$ は `q7`。次式で $f$ を復元できる。

$$
k_0=\left\lfloor\frac{128A}{128+A}\right\rfloor,\qquad
k=k_0+\bigl(b\oplus(k_0\bmod 2)\bigr),\qquad f=\left\lfloor\frac{k}{2}\right\rfloor\bmod 2.
$$

各入力 $x$ で $4^e\le x<4^{e+1}$ とすると、実際の $A$ は $\lfloor 128\sqrt{x/4^e}\rfloor-128$ に一致する。関数 $128a/(128+a)$ は増加し、単位区間での増分は1未満。左端床値とその次の整数のうち偶奇が $b$ に合う方を選べば、全入力で親の $f$ と一致する。$k$ を連続式から直接丸めた値とは2入力で差があるため、両者の置換は行っていない。上のビット式の不一致は0。8線で191語の到達表を得た。固定座標を選ぶモデルで7線以下は不成立。[整数式と次数の原票](receipts/pair11034.filtration.json) · [座標の探索原票](receipts/pair11034.support.json)

親は入口で `q9` から9本にCXし、その後に最初の桁上がりを作る。試作では `q5` を基準とするアフィン基底に移し、`q5` に $f$ を加える。基底を戻す前に、変換後の `q6` と `q35 XOR q6 XOR q5` の積を `q14` に出す。その後、基底を戻して9本への更新と `q9` の出力を得る。最後に $m$ によるZでHMRの符号を清算する。52 paidは補正積の生成と測定後の再計算も含む。5通りの座標・次数を比較し、9線の四次補間を採用した。親の最初の桁上がりに元からあるCCXは追加費用52に含めていない。[生成器](build_joint.py) · [差し替えゲート列](q9_joint36.ops)

## 除外できた構成

- **第14行をゼロ制御で実行し、出口だけを直す。** 11187でゼロ制御の36線と定数が張る空間の階数は33。親の出口を加えると42になる。各測定履歴を固定した回路で、CCXまたはCSWAPが追加できる独立なデータ方向は高々1。したがって、この構成には補正位相を含める前に9 paid以上が要る。42入力の証明データだけで階数を再計算できる。第14行の内部を組み替えるモデルにはこの下界は及ばない。[42入力の証明](receipts/boundary_certificate.json) · [区間途中の原票](receipts/joint_screen.json)
- **九つの固定座標上で四次項を少数の単純積に分ける。** 四次補間の零空間は2次元。4通りを列挙し、最高次の係数を二変数対で並べた行列の階数は34、36、34、34だった。四つの一次式の積はこの行列に高々6の階数しか寄与しないため、その形の積が少なくとも6項必要。中間値を共有するXOR–AND回路全般の積数下界には使えない。[原票](receipts/quartic_certificate.json)
- **q9を測定せず、保存した積のXORを重ねる。** 13積の空でない部分集合8,191通りを検査した。元の `q9` に加えた積のXORを、退避後の `q9` を含む生存線の二次式で消せる候補は、調べた6千余入力上では第13行単独だけだった。その1積を清算する再計算だけで、同じ行の削減0.75 paidを上回る。複数行で中間値の定義を変える構成は検査の範囲外。[原票](receipts/dirty_chart.json)
- **8積のブロック合成。** 二つのSAT構成は反例追加中に制限時間へ達した。積の片因子を固定して真理値表上の相方を走査するC++探索も実施した。8座標・8積の探索では最良で191語中29語の不一致が残った。いずれも一般的な8積解の否定には使えない。[SAT原票](receipts/pair11034.sat8_4_4.json) · [C++探索原票](receipts/descent_8_44.log)

照合した既存実装は、追加のクリーン線を仮定した14行の保持と、入口9235の次数3障害、最後の2積だけを上書きする構成。この研究では第14行の座標と出口の必要方向を調べ、連結した回路として費用を測定した。 [既存の保持スケジュール](../invsqrt36-expanded-windows-20261212/borrow_schedule.py) · [入口の次数障害](https://github.com/corcondor/gvqcc/blob/37b32ed27a06c10fe076da13b48758a2e92c9781/research/invsqrt36-csa-data-controls-20261212/debt/D3.md) · [末尾2積の検査](https://github.com/corcondor/gvqcc/blob/37b32ed27a06c10fe076da13b48758a2e92c9781/research/invsqrt36-csa-data-controls-20261212/debt/INPLACE.md)

HMR後の符号の清算と作業線の再利用には、Gidneyの一時ANDと桁上がりの測定消去、MeuliらのXOR–AND回路の合成を参照した。古典定数を加えるGidneyの加算器は、第14行の量子レジスタによる被加数には直接適用できない。 [一時AND](https://arxiv.org/abs/1709.06648) · [乗法複雑度に基づく合成](https://arxiv.org/abs/1908.01609) · [定数加算器の測定消去](https://arxiv.org/abs/2507.23079)

## 再現

リポジトリのルートから実行する。Python、NumPy、KickMixを使う。拡張検査はさらに `z3-solver` を使う。

```sh
python research/invsqrt36-q9-loan-20261212/reproduce.py --out ./q9-check --extended
```

探索を再実行する場合は、拡張検査で生成した座標表を使う。SAT原票の時刻は実行環境に依存する。

```sh
g++ -O3 -std=c++20 research/invsqrt36-q9-loan-20261212/masked_descent.cpp -o ./q9-descent
./q9-descent ./q9-check/chart8_44.txt 94014 5000
```

全KMBの非圧縮SHA-256は `b502c2e0320b4af0dd72f36d7ffaacd181a5762018d4920b4bf3a64d5e01b2f3`。[SHA一覧](SHA256SUMS)
