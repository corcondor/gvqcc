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

同じ2個の命令を `joined` の後段に対して調べ直すと、2番目の値を固定する入力は64,628件でした。指定した1本または2本の量子線のXORを片方の因子にする527形を試し、全域を満たす式は0でした。符号補正をそのまま使う条件で残る783,215件は共通でした。[joined に対する原票](receipts/predecessor-joined-cegis.json)

前の行の具体的な代入式を固定し、測定結果を一つずつ立てて以後に使えるZ・CZを合算しました。8,441入力のうち、`b97` の枝では位相差が1,847入力で現れます。変更開始から終端までの自由な符号空間の階数は4,670で、目標を加えると4,671です。この枝の補正には、追加課金なしでは足りません。`b1984` と `b2011` は同じ標本で線形包に入りました。[b97の双対反例](receipts/debt-b97.json) · [b1984の原票](receipts/debt-b1984.json) · [b2011の原票](receipts/debt-b2011.json)

### 末尾3行の補正積の生存期間

公開済み11積案の768到達語を再生成しました。最終出力を張る空間を $Y$、11積の途中値も含む空間を $B$、残せる位相補正の方向を $U$ としました。無料の補正だけでは $B\cap D_2(U)$ を反復しても次元13で止まりました。共有積を最終出力から生成する場合は、その一つの選択を緩和して $D_2(Y)$ の全方向を $U$ と掛け合わせても次元15でした。独立に作る二つの補正積の積も許すと次元16です。全出力を作った後に21次元分が生存する清算手順では、これらの補正だけでは全方向を処理できません。[公開された11積案](https://github.com/corcondor/gvqcc/blob/cc1b618933a6fd2e7b3d55751229c6e970cc0b7f/research/invsqrt36-suffix-rows-20261212/pair/TRIPLE.md) · [閉包の検査器](triple_shared.py) · [原票](receipts/triple-shared.json)

補正積を作る時点で $Y$ の外の1方向も残す場合は、$B/Y$ の非零2,047方向を調べました。共有積を保持できる緩和では36方向が次元22に届きました。共有積自身の消去も終端条件に入れると、36方向すべてで元の $B$ の閉包は次元16に止まりました。共有積を加えた後、元の無料閉包を越える最初の方向が生まれるには、共有積を $B$ で剰余した列が、元の無料閉包の二次式の剰余に入る必要があります。検査では、この条件を満たす剰余をすべて同時に使える緩和でも次元を比較しました。対象は11積の固定データ式と、全出力を作ったあとの二次補正です。[借りる方向と共有積の消去の原票](receipts/triple-shared.json)

## 公開Verifierと再現

公開Verifierで全3,133,452入力を各64ショット検査し、両saltともPASSしました。入力復元、補助線の初期化、位相許容値の検査で失敗は0件です。最悪入力は両saltとも716で、位相誤差は許容値の99.85689384%でした。

| salt | 検証ショット数 | `joined` の実測費用 | 統合版の平均実行paid | 統合版の実測費用 |
|---|---:|---:|---:|---:|
| default | 200,540,928 | 59,900.53065 | 1,426.56305 | [59,896.03895](receipts/default64.json) |
| notebook | 200,540,928 | 59,900.50497 | 1,426.56302 | [59,896.03714](receipts/notebook64.json) |

両saltの全1,166チャンクについて、入力範囲とKMBのSHA-256から導かれるseedを照合し、実行paid、許容誤差の余裕、合成込み費用を原票から再計算しました。notebook saltはWindowsのメモリ不足で中断したため、同じ条件で完了済みのチャンクを照合し、残りを実行しました。[defaultの全チャンク](receipts/default-chunks.jsonl) · [notebookの全チャンク](receipts/notebook-chunks.jsonl)

Python 3.12.10、NumPy 2.5.5、KickMix 1.0.0を使用しました。Windowsでは公開検証器自身が計算した参照値を読み取り専用で共有し、同じチャンク処理と集計を使いました。先頭10,752入力で直接実行と照合し、688,128ショットの原票が完全に一致しました。[直接実行](receipts/smoke-direct.json) · [並列実行](receipts/smoke-shared.json)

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
python pair_cegis.py joined-predecessor.json --joined joined.kmb
python phase_debt.py predecessor.json predecessor-debt.json
python debt_span.py predecessor.json b97.json --coin 97 --samples 8192
python triple_shared.py triple-shared.json --scan-borrowed
python verify_shared.py joined_merged36.kmb verifier-run --workers 7
```

`verify_shared.py` は各チャンクの原票を逐次保存します。同じKMB、検証器、salt、入力範囲、ショット数、バッチ幅の組で再実行すると、記録済みのチャンクを照合して続きから検査します。参照値の作成とチャンク処理は公開検証器に委ねます。
