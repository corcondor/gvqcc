# InvSqrt 36Q　交換制御と測定符号の同時合成

**採用候補は [double36.kmb](double36.kmb)。36Q、一般角33、期待1,425.9375 paid。** 親の [flex36.kmb](https://github.com/corcondor/gvqcc/blob/25da4445f8cc86a2b3fdf4346548882278414bd9/research/invsqrt36-free-intermediates-20261212/flex36.kmb) から期待0.375 paid、回転合成込みの期待費用で13.5を削減した。1,400 paid まで25.9375残る。原回路制作者は Syed Asad Ali。[NOTICE](NOTICE) と [LICENSE.txt](LICENSE.txt) を参照。研究ブランチ用。Kaggle 未提出。

## 結果

|実装|期待paid|区間の期待paid|default 64|notebook 64|
|---|---:|---:|---:|---:|
|[flex36](flex36.kmb) 親|1426.3125|39.5|[59887.01504](base/flex_default64.json)|[59887.01603](base/flex_notebook64.json)|
|[delay36](delay36.kmb) 生成を分岐まで遅延|1426.296875|39.484375|[59886.45960](default64.json)|[59886.46011](notebook64.json)|
|[split36](split36.kmb) 補正を複数時点に分配|1426.25|39.4375|[59884.75683](split_default64.json)|[59884.78215](split_notebook64.json)|
|[orbit30_739](orbit30_739.kmb) 列別に制御を再合成|1426.1875|39.375|[59882.52161](orbit_default64.json)|[59882.53012](orbit_notebook64.json)|
|[distant36](distant36.kmb) 0番と8番を共有|1426.0625|39.25|[59878.04401](far_default64.json)|[59878.02083](far_notebook64.json)|
|[double36](double36.kmb) さらに3番と5番を共有|**1425.9375**|**39.125**|[59873.50339](double_default64.json)|[59873.52492](double_notebook64.json)|

各saltで全3,133,452入力×64回、200,540,928ショット。親の原票は25da444に収録されたもの。5つの新回路は配布された[公開Verifier](verify_submission_invsqrt.py)で実行した。最悪入力716、許容値に対する誤差比0.9985689384124458、回転精度3.034714522048628e-13は共通。有限ショットの費用はサンプリングで変動する。採用の比較には古典条件の厳密な分岐確率から求めた期待paidを使う。

|指標|親|double36|
|---|---:|---:|
|期待CCX|1347.6875|1347.6875|
|期待CCZ|24.625|24.25|
|CSWAP|54|54|
|期待HMR|1167.4375|1167.4375|
|合成前の期待T|5.5|5.5|
|合成込み期待費用|59887.018456|59873.518456|
|静的なToffoli相当命令数|1547|1552|
|変更窓の実行上限|44|44|
|命令数|19964|20183|
|反応深さ|1375|1377|

[費用原票](cost.json) と [命令分布](distribution.json)。条件付き命令を両枝とも足すと静的に5個増える。実行頻度を掛けるとCCZが0.375減る。交換の準備を6積から4積に減らし、符号補正と復元で期待2 CCXを使い直す。従ってCCX自体の純減は0。精度・角度・回転数は変更していない。

## 何を探索したか

- [回路方程式と探索法](METHOD.md)。クラスごとに同じ出力を出す交換の実行パターンを列挙し、アフィン制御が許すパリティ条件を同時に課した。交換後に何を測るかも変えた。採用版は [double.py](double.py) と [変更命令](double.ops) で再現できる。
- [5線の交換網](NETWORK.md)。各列の入出力符号を固定したモデルで6段を除外した。制御全体を先に生成する場合の下限は3積で、これを達成する回路もある。3積に絞ると消去に支払いが移り、4積の採用版を上回らなかった。
- [末尾3行と係数生成](LOCAL.md)。前回の28空間と、別のXOR出力52件に部分回路・補正の検査を追加した。[10積化](TEN.md) は固定入出口で除外できた。外の16線を定数にしても全局所語が残る。[係数区間](coefficient/README.md) の5積試験は開発中のコンパイラ設定による相違を明記した。これらは全体の最小paidを示すものではない。
- [全候補の費用](all_costs.json) と [KMBの直接等価性検査](certify.log)。親の前後の命令が同一であることを確認し、変更区間で全36線、未使用を除く古典状態、測定による符号、多重条件、回転を照合した。測定結果を独立な変数とし、各係数を全入力のビット列にした。候補発見用の8,192入力で止めず、最終ファイルを読み直して確認した。

## 候補の数え方

新しい構築結果は59ファイル。このうち alt120_390_771 と routed16_120_390_771 は同じバイナリなので、新規の異なるKMBは58本、親を含めると59本。全新規ファイルで等価性を検査。公開Verifierの両salt×64は上表の5本で実施した。

|系列|検査した構築結果|最良paid|原票|
|---|---:|---:|---|
|初期の遅延・分配・交換網・遠距離共有と採用版|9|1425.9375|[build](build.log)・[two](two.log)・[revised](revised.log)・[distant](distant.log)・[double](double.log)|
|前半列を通った19通りの対の組合せ|17本成立、2通りはC列不成立|1425.9375|[batch](batch.log)|
|3積で残る10空間から追加復帰と補正順を選択|33|1425.9375|[recover](recover.log)|

期待値が最良で同率の6本は double36、alt51_390、alt51_408、alt120_771、routed5_120_771、routed16_120_771。同率のうち、主要な設計変更が再現しやすく、両saltの全数検査を完了した double36 を採用候補とした。命令数最少の選定ではない。

## 再現方法

Python 3.12、NumPy、KickMix配布版1.0.0、g++ 14、assert有効。[ハッシュ一覧](SHA256SUMS)。再現スクリプトは一時コピーで実行する。

~~~bash
bash reproduce.sh proof
bash reproduce.sh audit
bash reproduce.sh switches
bash reproduce.sh generate
bash reproduce.sh local
bash reproduce.sh ten
bash reproduce.sh coefficient
bash reproduce.sh verify
bash reproduce.sh verify-all
~~~

proof は採用版の再構築、全域照合、局所分布、原票の照合。audit は全KMBの確率計算と全域等価性。switches は交換網と制御空間の探索。generate は全候補の再作成。local と ten は3行の検査。coefficient は保存した切断表からの検査で、REBUILD=1 なら切断表も再計算する。verify は採用版、verify-all は上表の新規5本を再実行する。実行には時間を要する。

背景として [Meuli ほかのXAG合成](https://doi.org/10.1038/s41534-021-00514-y) と [Gidneyの一時AND消去](https://arxiv.org/abs/1709.06648) を参照した。本ディレクトリの交換条件、列挙件数、局所下限、費用はこの回路に対する計算結果である。
