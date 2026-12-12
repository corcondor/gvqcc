# InvSqrt 36Q　測定枝の費用を共有する条件と10積の検査

原回路の制作者はSyed Asad Aliです。[帰属とライセンス](../invsqrt36-free-intermediates-20261212/NOTICE)

比較基準は `25da444` の **36Q、一般角33回、期待1,426.3125 paid** の `flex36.kmb` です。425命令の置換を再生成して実KMBと照合し、全3,133,452入力・全測定履歴の記号等価性を再現しました。保存済みの公式原票と回路のSHA-256も照合しました。defaultとnotebookの費用はそれぞれ59,887.01504と59,887.01603です。今回の探索からこの費用を更新する完全回路は得られていません。[基準KMB](../invsqrt36-free-intermediates-20261212/flex36.kmb) · [再検証原票](receipts/flex_baseline.json)

## 幅20で残せるデータ

公開の926回路方程式から、適応補正の下界が1.75 paid以下だった28候補を再取得した。前半10積のあと、まだ $B_{21}$ を持たない入口で、消す1方向の双対汎関数を列挙した。$B_6,B_8$ は次の積の制御・アフィン項に使うので保持し、既に生成済みの出口も保った。残る線の二次式で測定位相を清算できる場合に限り、空いた線に $B_{21}$ を格納する。

28候補で成立した配置は計14,119通り。このうち722通りは公開の閉包下界により2.125 paid以上となった。残りの13,397通りは、この判定だけでは補正可能か未確定。候補25については $B_{10}$ を消すマスク128で136命令の準備回路を生成した。11積、局所20線。全域・任意の測定結果で、保持列と払うべき符号が一致し、周囲16線も一致することを記号検証した。これは出口の残存データを消去する前の回路である。[全配置原票](receipts/placements.json) · [準備回路](chart25.ops) · [準備の記号検証](receipts/chart25.json)

## 同じ接頭履歴から分かれる位相を同時に解く

選んだ測定順で、生存空間 $U_i$ を持つ節の各子に、清算可能な残符号のアフィン集合 $R_{i,0},R_{i,1}$ を置く。次に測る列を $v$ とすると、二つの子で共通の前払い符号を使えるのは、残符号が $R_{i,0}\cap(R_{i,1}+v)$ に入る場合である。各葉の総paidを整数の上限 $c_\ell$ として、節で使える全位相を次数空間に緩める。

$$
R_i=D_{2+\min_{\ell\succeq i}c_\ell}(U_i)
+\bigl(R_{i,0}\cap(R_{i,1}+v)\bigr).
$$

探索の根では残符号を0とする。全枝で共通の係数は交差演算で一度だけ決める。各節で同じ総paidの上限を再利用できるので緩和である。補正積が各データ測定後の残存線から順に二次で生成可能とする公開下界の仮定を使う。保持積の消去を物理的に合成する段階では、この緩和に残るだけでは足りない。

個別清算では除外されていた16候補の公開逆向き経路に対し、未処理符号を全部清算するか、すべて保留するだけの動的計画では14候補が2.5 paid、2候補が3.0 paidの次数費用だった。この限定モデルでは保留だけによる純減は得られない。一方、部分清算を許した上記の線形緩和では、調べた9経路のうち8経路に1.625 paidの分岐表が残った。例えば候補25の $B_1\to B_4+D_{14}\to D_{18}$ では、葉を測定結果の辞書順に並べた上限 $(0,1,2,2,2,2,2,2)$ が線形条件を満たす。候補31の選んだ順序では1.75以下の表が存在しなかった。測定順を変えた候補31全体を排除する結果ではない。[全清算・保留の計算](receipts/whole_debt.json) · [分岐表の原票](receipts/phase_capacity.json)

## 共有積を実際の1 CCXに制限する

後段の符号 $h$ を一つの共有積 $P$ とCZで処理する条件は、$h\in D_2(U_{\rm last})+P\,U_{\rm last}$。その二次項を消せるよう、一本の $P$ は最後にも残るアフィン因子2本の積に制限した。候補25ではこの条件を満たす19種類の積を得た。先行測定の結果が1の枝で、残り1 CCZで第2測定の両方の符号を処理するには、2枝の差 $B_4+D_{14}$ が $D_3(U_2+\langle P\rangle)$ に入る必要がある。18種類はここで不成立。残った1種類では、第1測定の位相を共通の前払い符号と第2測定後の三次式へ分割する線形方程式が不成立だった。末尾の測定方向も動かした試行を収録した。[共有積の条件](receipts/adaptive_share.json) · [第2・第3測定を選び直す検査](receipts/adaptive_reorder.json)

候補840系などには、前段の3 paidと末尾の1 paidを共有する別の案も試した。候補840の公開順では、後段から求めた19種類の積のうち1種類だけが先行符号を四次以下にできた。さらに1 CCXと1 CCZに分解する条件を課すと、四次部分の因子候補が残らなかった。この場合も、補正用の積の保持・清算条件または測定の境界を変えれば仮定から外れる。[2測定での共有探索](receipts/shared_chain.json) · [19候補への拡張](receipts/path_screen.json)

## 候補25の完全回路

候補25を3測定とも実装し、符号と入力、出力、補助線、古典ビットの参照を全3,133,452入力・全測定履歴で確認した。個別清算の枝で使うpaidは順に3、2、1。期待補正は3.0 paid、11積を含む386命令の局所費用は14.0 paid。36Q・一般角33回の試験KMBを生成して読み直すと、期待1,427.3125 paid、回転合成込み期待費用59,923.01846だった。基準より総費用が36増えるため不採用。両saltの公式原票は基準版についての値である。[実験用KMB](case25_rejected.kmb) · [局所回路の原票](receipts/build_paths_25.json) · [全KMBの費用と記号検証](receipts/case25_cost.json)

## 10積にする場合の必要条件

最初の $k$ 積を作り終えたアフィン空間を $U$、出口を $Y$ とする。残りの予算が $r=\dim((U+Y)/U)$ に等しいなら、各ANDで独立な方向を1本ずつ増やす必要がある。最初のANDからすべての新しい方向が $U+Y$ に含まれる。各商の方向について $f=L+ab$ を解き、見つかった方向を加えて同じ検査を再帰した。因子は固定した線の組に限らず、利用できる全アフィン式を許した。二次係数の条件を通過した形に対し、因子を求める連立方程式を全て解いた。

| 対象 | 固定した前半 | 異なる入口空間 | 入口から増やす必要のある方向 | 10積で完了 |
|---|---:|---:|---:|---:|
| 出口順を維持する926案 | 6積 | 316 | 各4 | 0 |
| 出口順を維持する926案 | 7積 | 316 | 各3 | 0 |
| $B_{20}+B_{21}$ を先に作る48案 | 6積 | 4 | 各4 | 0 |
| $B_{20}+B_{21}$ を先に作る48案 | 7積 | 4 | 各3 | 0 |

同じ前半長で2系統の入口空間に重複はなく、どちらも計320種類である。6積を固定した場合、第7積に使える方向は各入口で1つ存在するが、その次の1積が全て不成立。7積を固定した場合は、次の1積の時点で全て不成立だった。因子探索の上限に達した例は0。前半から別の空間を生成する10積回路はこの判定の範囲外である。[926案・前半6積](receipts/ten_at_six.json) · [926案・前半7積](receipts/ten_product.json) · [48案・前半6積](receipts/ten_xor_at_six.json) · [48案・前半7積](receipts/ten_xor_at_seven.json)

## 再現

Python 3.12、NumPy、KickMix 1.0.0を使った。前段の公開データとコードは上位の `invsqrt36-free-intermediates-20261212` を参照する。次はこのディレクトリで実行する。

```sh
python certify_chart.py --baseline receipts/flex_baseline.json --receipt receipts/chart25.json --out-ops chart25.ops
python placement.py --receipt receipts/placements.json
python whole_debt.py --receipt receipts/whole_debt.json
python phase_capacity.py --receipt receipts/phase_capacity.json
python adaptive_share.py receipts/placements.json --receipt receipts/adaptive_share.json
python adaptive_share.py receipts/placements.json --replace-suffix --receipt receipts/adaptive_reorder.json
python shared_chain.py --quartic-limit 500000 --receipt receipts/shared_chain.json
python path_screen.py receipts/placements.json --candidates 25,26,27,28,29,30,31,32,33,34,35,36,126,794,846,847,357,564,840 --limit 12 --receipt receipts/path_screen.json
python ten_product.py --prefix 6 --receipt receipts/ten_at_six.json
python ten_product.py --prefix 7 --receipt receipts/ten_product.json
python ten_product.py --family xor-second --prefix 6 --receipt receipts/ten_xor_at_six.json
python ten_product.py --family xor-second --prefix 7 --receipt receipts/ten_xor_at_seven.json
python build_paths.py receipts/placements.json --cases 25 --extra-first --receipt receipts/build_paths_25.json --out-ops case25_trial.ops
python write_trial.py case25_trial.ops --out case25_rejected.kmb --receipt receipts/case25_cost.json
```
