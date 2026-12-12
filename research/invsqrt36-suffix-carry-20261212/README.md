# InvSqrt 36Q　サフィクスからの加算器再合成を既存の統合版に接続

原回路の制作者は **Syed Asad Ali** です。帰属とライセンスを [NOTICE](NOTICE) に記載しています。

[統合回路](joined_merged36.kmb) は **36量子ビット、一般角33回、期待1,426.5625 paid** です。`joined.kmb` の二つの加算器置換を、前回の `merged36.kmb` に組み込みました。前回の統合版からの純減は **1.0 paid**、指定された `path36.kmb` からの純減は **1.125 paid** です。回転合成込みの期待費用は **59,896.01846** です。

| 回路 | 期待CCX | 期待CCZ | CSWAP | 期待HMR | 実行期待paid | 回転合成込み期待費用 | 命令数 | 反応深さ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `path36` | 1,362.8125 | 10.875 | 54 | 1,182.3125 | 1,427.6875 | 59,936.51846 | 22,083 | 1,526 |
| `merged36` | 1,348.6875 | 24.875 | 54 | 1,168.4375 | 1,427.5625 | 59,932.01846 | 19,564 | 1,373 |
| `joined` | 1,361.8125 | 10.875 | 54 | 1,181.3125 | 1,426.6875 | 59,900.51846 | 22,303 | 1,527 |
| `joined_merged36` | **1,347.6875** | 24.875 | 54 | 1,167.4375 | **1,426.5625** | **59,896.01846** | **19,784** | **1,374** |

`paid` は実行したCCX、CCZ、CSWAPを合計した値です。分岐を二分決定図で追い、各ゲートの実行確率を集計しました。回転合成込みの期待費用は公開親と同じ合成精度で計算しました。入力3本と生成したKMBはSHA-256で照合できます。[生成時の費用と記号検証](receipts/integration-symbolic.json) · [KMBのSHA-256](CIRCUITS.sha256)

## 出口の必要量から行をつなぐ

`8d8824d` が固定する `path36` の期待paidは1,427.6875です。前回の `9614af6` の `merged36` は、手前の14加算区間と `q7` の条件付き復元を組み込んで1,427.5625でした。新しい `cc1b618` の `joined` は `path36` を親としています。[path36](https://github.com/corcondor/gvqcc/tree/8d8824df57fb8d9d074f1f367a46c7482a13c5d6/research/invsqrt36-conditional-arithmetic-20261212) · [merged36](https://github.com/corcondor/gvqcc/tree/9614af672504f3961d56eb8a4da777b2da6fe791/research/invsqrt36-measurement-bases-20261212) · [joined](https://github.com/corcondor/gvqcc/tree/cc1b618933a6fd2e7b3d55751229c6e970cc0b7f/research/invsqrt36-suffix-rows-20261212)

時点は先頭23宣言を除いた `path36` の0始まりの命令番号です。公開 `joined` の主区間 `[19596,20116)` では、キャリー22個の出口への写像に11個の独立方向がありました。単独の値を要求する2個、他の値との組合せを要求する18個、途中の算術・符号処理に使う2個です。第1行と第2行の出力を $V,Y$ とすると、出口に $V+Y$ として現れる位置を使って第3行の積を前倒しできました。中間値 $M$ を $u(M+q_{26}+K)=0$ で制約し、$u=0$ の入力に自由度を残しています。二つの測定に同じ補正用の積を使ったことで、この区間を25.00から24.25 paidに削減しています。末尾の `[21338,21505)` は8.50から8.25 paidです。[公開版の数式・合成・下限](https://github.com/corcondor/gvqcc/blob/cc1b618933a6fd2e7b3d55751229c6e970cc0b7f/research/invsqrt36-suffix-rows-20261212/THEORY.md) · [公開版のキャリー分類](https://github.com/corcondor/gvqcc/blob/cc1b618933a6fd2e7b3d55751229c6e970cc0b7f/research/invsqrt36-suffix-rows-20261212/cuts.json)

統合では二つの変更区間の前後と間で共通命令列を照合しました。`merged36` の手前の変更で追加した古典ビットと `joined` が追加したビットは互いに異なります。`merged36` の実際の入口状態から再計算し、全3,133,452入力と任意の測定結果で、出口全36線、符号、一般角の位相、後続が読む古典値を一致させました。[生成器](integrate.py) · [記号検証原票](receipts/integration-symbolic.json)

## 前の行と次の行で何を除外したか

`[19417,20235)` を囲む境界を選び、終端で必要な36線の値と測定位相を調べました。2〜3個の積を抽象的なビットに置き換え、その組合せのうち終端状態と一致するものを集計しました。93通りの候補では、個別に値が固定される入力と、XORだけが固定される入力を評価列で区別しています。[逆向きの制約を計算するコード](observability.py) · [初期候補原票](receipts/observability.json)

| 固定する区間 | `path36` の期待paid | 出口で増える非線形方向 | 確認した支払数の下界 |
|---|---:|---:|---:|
| 前の行と第1行 `[19417,19813)` | 25.5 | 11 | 12 |
| 改良された2行の範囲 `[19596,20113)` | 25.0 | 11 | $11+(1-2^{-9})$ |
| 第2行と後続行 `[19813,20235)` | 22.5 | 10 | $10+(1-2^{-8})$ |
| 後続の1行だけ `[20113,20235)` | 9.5 | 9 | 9 |

表の下界は対象区間の出口を保ち、局所の位相補正にZ・CZと有料のCCX・CCZ・CSWAPを用いる場合です。新たな角回転やTを用いて符号を作る構成には適用しません。出口の方向を11個生成するには少なくとも11積が必要です。前の行を含む区間では、11積の全てが出口方向を担うときに必要な最初の新しい二次方向が存在しないため、12積に上がります。第1行と第2行の区間では、その条件の下で無料補正の空間を法とする符号方向が9個あります。後続の1行だけを同じ出口で作る案の改善幅は高々0.5 paidです。[下界の計算](window_bounds.py) · [9区間の原票](receipts/window-bounds.json)

4か所の行末で、以前のキャリーを残したまま、最後の2個のデータ積を2個のまま実行できるかも調べました。保持した状態は定数込みのアフィン階数37で、36本のアフィン座標に空きがありません。出口の二つの増分から、最初の積のあとにあり得るアフィン空間を三つに絞りました。どの空間でも、最後に必要な関数が二次以下の空間に入りませんでした。行末の出口を固定して保持線を1本増やすこの形では3個以上のデータ積が必要です。[行末の下界の計算](tail.py) · [原票](receipts/tail-sample.json)

### 前の行の反例駆動合成

前の行の命令19419、19438について、最初の積を省き、2番目の積が必要な条件だけを終端 `20235` から引き戻しました。第1積を0としたとき、全入力で第2積に有効な値があり、100,910入力でその値が一意でした。最初の16語から始め、全域で失敗した語を反例として23回追加しました。2番目の積を次の式に変えると全3,133,452入力で出口データが一致します。各 $q_i$ は変更後の命令19438の直前の値です。

$$
(q_{20}+q_8)(q_{23}+q_{19}+q_8+q_2)+q_8 .
$$

元の位相命令を使い、第2積を測定結果に依存しない値に固定すると、どちらに設定しても符号とデータを両立できない入力が **783,215** ありました。具体的な代入式をゲートに変換したところ、終端の符号差は **1,320,933入力** で残りました。中間の出力は19596や20116の時点でも変わりました。その部分だけを公開 `joined` に追加する候補としては採用していません。もう一つの境界 `[19849,20086]` の組では、最初の積を0にした時点で、次の積の両値が出口データの条件を満たさない入力が541件ありました。[反例を追加する探索](pair_cegis.py) · [前の行の原票](receipts/predecessor-cegis.json) · [実ゲートに変換した符号差](receipts/predecessor-debt.json) · [もう一つの境界の原票](receipts/row-head-cegis.json)

## 公開Verifierと再現

Python 3.12.10、NumPy 2.5.5、KickMix 1.0.0を使用しました。本番の両salt×64ショットを実行中です。Windowsでは公開検証器自身が計算した参照値を読み取り専用で共有し、同じチャンク処理と集計を使いました。先頭10,752入力で直接実行と照合し、688,128ショットの原票が完全に一致しました。[直接実行](receipts/smoke-direct.json) · [並列実行](receipts/smoke-shared.json)

このディレクトリから、固定コミットの `joined.kmb` を取得し、アサーションを有効にして実行します。

```bash
gh api -H 'Accept: application/vnd.github.raw+json' 'repos/corcondor/gvqcc/contents/research/invsqrt36-suffix-rows-20261212/joined.kmb?ref=cc1b618933a6fd2e7b3d55751229c6e970cc0b7f' > joined.kmb
python integrate.py joined.kmb rebuilt.kmb rebuilt.json
cmp joined_merged36.kmb rebuilt.kmb
sha256sum -c CIRCUITS.sha256
python observability.py observability.json
python window_bounds.py bounds.json
python tail.py tail.json
python pair_cegis.py predecessor.json
python phase_debt.py predecessor.json predecessor-debt.json
python verify_shared.py joined_merged36.kmb verifier-run --workers 12
```

`verify_shared.py` は各チャンクの原票を逐次保存します。同じKMB、検証器、salt、入力範囲、ショット数、バッチ幅の組で再実行すると、記録済みのチャンクを照合して続きから検査します。参照値の作成とチャンク処理は公開検証器に委ねます。
