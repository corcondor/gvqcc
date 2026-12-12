# InvSqrt 36Qの連続CSAと作業線の生存解析

原回路の制作者は Syed Asad Ali です。帰属と Apache-2.0 ライセンスは継承元に収録しています。[NOTICE](../invsqrt36-free-intermediates-20261212/NOTICE) · [ライセンス](../invsqrt36-free-intermediates-20261212/LICENSE.txt)

比較基準は研究コミット `a2b94a4a` が再検証した `flex36.kmb` です。幅36量子ビット、一般角回転33回、期待1,426.3125 paidです。今回の `csa36.kmb` は最初の2行の桁上がり保存加算（CSA）を共同で計算します。回転角テーブルを保持し、全回路の期待費用は **1,425.3125 paid、回転合成込み59,851.01846** です。親・新回路の反応深さはともに1,375です。シンボリック等価性の検査は全3,133,452入力と全測定履歴で完了しました。[基準実回路](../invsqrt36-free-intermediates-20261212/flex36.kmb) · [新しい実回路](csa36.kmb) · [費用・等価性原票](receipts/csa_cost.json)

命令番号は公開ライブラリ KickMix で回路を文字列化し、先頭の宣言23行を外した0始まりです。区間の右端は含めません。paidは実行されるCCX・CCZ・CSWAPの個数です。期待値は古典測定のガードを二分決定図で集計した値です。Kaggle への提出や main へのマージは行っていません。

公開Verifierは default、notebook の両saltについて、全3,133,452入力を各64ショット、各200,540,928ショットでPASSしました。最悪入力は716、最大誤差は許容値の99.85689384%です。保存した全チャンクを別途集計し、ショット範囲、実行費用、回転回数、最小余裕と実回路SHA-256を確認しました。Native KickMix で同じシードを使った768ショットの比較でも、位相・入力復元・補助線の不一致は0件でした。[default原票](receipts/default64.json) · [notebook原票](receipts/notebook64.json) · [Native原票](receipts/csa_native.json)

| salt | 親の実測費用 | 新回路の実測費用 |
|---|---:|---:|
| default | 59,887.01504 | 59,851.04179 |
| notebook | 59,887.01603 | 59,851.05686 |

## GitHubで確認した探索範囲

| 出典 | 固定した条件と既知の結果 | 今回の比較での扱い |
|---|---|---|
| PR #612 | 65個、328セルの順方向加算を復元し、キャリーの座標を変更。期待paidは同じ。 | 既存のキャリー座標への書き換えを再探索しません。 |
| PR #614、#616 | 同値な積の寿命延長、データとキャッシュのアフィン座標を変更。36Qでのpaid純減は得られず。 | 今回のCSAは別の積の和を生成する場所を変え、出口の量子線を使って中間積を保持します。 |
| PR #640、#679 | #640は37Qでキャリーを適応的に保持。#679は36Qの別の親でq35を33 paidで復元し、全回路の費用は増加。 | q35を消す既存の分岐は再実行せず、現行親における未使用の3線と、行によって使用のないデータ線を調べます。 |
| `5c10df8` | `path36` の [19596,20235) で条件集合を緩和した候補。出口データ・測定位相の不一致で不採用。 | 同じ区間・同じ出口条件で再探索しません。 |
| `987c9bf`、`c2cb133`、`a2b94a4a` | 末尾三行、末尾交換網、単独の `b1403`、固定した末尾部分の10積判定。 | 今回は早い側の [9235,11187) とCSAの入口から折り返しまでを扱います。 |
| PR #685、#686 | 34Q混合基数の回転削減、36Qで33→32回転。旧33回転回路より費用が高い。 | 今回の比較は一般角33回と同一回転角で行います。 |

[PR #612](https://github.com/corcondor/gvqcc/pull/612) · [PR #614](https://github.com/corcondor/gvqcc/pull/614) · [PR #616](https://github.com/corcondor/gvqcc/pull/616) · [PR #640](https://github.com/corcondor/gvqcc/pull/640) · [PR #679](https://github.com/corcondor/gvqcc/pull/679) · [PR #685](https://github.com/corcondor/gvqcc/pull/685) · [PR #686](https://github.com/corcondor/gvqcc/pull/686) · [5c10df8](https://github.com/corcondor/gvqcc/tree/5c10df8209851cb9a5d130cf66f3a0c649c5dfc4/research/invsqrt36-joint-suffix-care-20261212) · [987c9bf](https://github.com/corcondor/gvqcc/tree/987c9bfaf3f11364f65fdd4d43ef22613c99d705/research/invsqrt36-observable-resynthesis-20261212) · [a2b94a4a](https://github.com/corcondor/gvqcc/tree/a2b94a4a31c060dbd666dbd8a92bdadfbe9f8ae9/research/invsqrt36-flex-adaptive-resynthesis-20261212)

## 最初の2行を6積から5積へ

利用者が共有した Gemini の報告から、`path36.kmb` の [18392,18480) の5積解と作業線の保持方針を引き継ぎました。この区間は `flex36.kmb` の [15873,15961) と命令列が一致し、既存の改善は入っていませんでした。報告が指すアーカイブと `somss36.kmb` の実ファイルは、GitHubのブランチ・PR検索と作業領域では見つかりませんでした。保存済みの親回路から独立に式を導出し、新しい配置を生成しました。

入口の `q5,q6,q10,q11,q12,q20,q26,q33` を順に $a,b,c,d,e,f,g,h$ とします。和は XOR です。最初の2行が作る下位キャリー2本を含めて、出口を次の5積で生成します。

$$
\begin{aligned}
P &= (a+b)(a+c),\\
Q &= (a+d)(c+h),\\
J &= (b+d)(e+h),\\
Y_0 &= 1+e+h+P+Q,\\
Y_1 &= (a+e+P)(a+b+e+h+Q)+J+a+c+f+h+Q,\\
Y_2 &= J+(a+c+d+f+Q)(1+a+c+Q+Y_1)+a+c+f+g .
\end{aligned}
$$

$Y_0,Y_1,Y_2$ はそれぞれ `q8,q9,q24` に置きます。$J$ を出口の `q24` に直接生成します。最後の項のANDを同じ線に加えるため、$J$ 自体を別に測る必要がありません。$P,Q$ の生成因子は最後まで復元可能で、各HMR（X基底測定とリセット）の符号をCZで清算します。親の局所88命令・6 CCX・6 HMRは72命令・5 CCX・2 HMRになりました。一般角の二進角度テーブルもバイト単位で一致します。

初めに $P,Q$ を固定し、元の8入力が張るアフィン空間で3番目の積を選びました。アフィン項を法とした2次元因子空間10,795通りを列挙しました。あと2積で出口を作る場合、各積の剰余は残りの出口が張る空間に属します。各候補因子 $a$ は $aF$ が2次以下になる必要があります。必要な因子を核空間へ絞り、一方の因子を固定して他方を線形方程式で求めました。この条件で5積の解を1つ得ました。最初の5積を自由に選ぶ証明ではありません。[探索原票](receipts/csa_search.json) · [実際のゲート列](csa36.ops)

同じ8入力、同じ3出口では4積以下の回路はありません。出口の剰余の次元は3で、代数次数は順に2、4、5です。最初に作る積の次数は2以下です。2次の出口 $Y_0$ の交代行列の階数は4なので、最初の1積では生成できません。4積の予算なら、最初の1積が唯一の出口以外の方向になります。その後は各積で出口方向を1つ増やす必要があり、次数から $Y_0$ の次に $Y_1$ を作る順序に限られます。最初の積10,795通りのうち $Y_0$ まで作れる20通りを得ました。次の1積で $Y_1$ を作れた構成は0通りでした。境界外にある関数を追加の入力として使う構成には適用しません。[4積不存在の原票](receipts/csa_lower.json)

## 内部7行と折り返しまでの検査

[15961,16205) の内部7行は、上位キャリーを `q24` に加えるまでは、下位の演算が `q24` を参照しません。そこで、下位の演算を固定し、上位だけを複数行まとめて別の時刻に生成する検査を実装しました。各時刻の線形な寄与は XOR で自由に合算し、残りを1～2積で `q24` に加えるとしました。親と同じ境界で全キャリーの値を照合する検査や、前回の末尾11積の探索とは異なる制約です。

連続する2〜7行の21区間を4,384入力の固定測定履歴で検査しました。線形方程式で不成立だった時刻を除き、1積、または既存1積に追加の1積を組み合わせる19件と、2積の時刻と両因子を自由とした23件を制約ソルバーZ3で調べました。すべて不成立で、時間切れは0件でした。この判定は下位のデータ計算を変更せず、追加の積を `q24` に直接加える構成に適用します。既存の下位キャリー自体を別表現にする構成は含みません。[21区間の原票](receipts/upper_strip.json) · [1積の因子検査](receipts/upper_sat.json) · [2積の因子検査](receipts/upper_sat_two.json)

また、折り返しの16222では、定数と全36線のアフィン階数は37です。元の生存値を全て保持して座標だけを変える場合、追加の空線を確保できません。折り返しの前後6時点について、全入力を使った階数と実際に0の線を原票に保存しました。[折り返しの幅の原票](receipts/csa_turnaround.json)

## 連続14加算器で4本目を使える条件

`path36` の [9235,13770) に対応する `flex36` の [9235,11187) を調べました。命令列は以前の書き換えで短くなっていますが、14個の対象CCXが残っていて、各CCXの実行確率は3/4です。早く測っていた積を空線にSWAPして保持し、元の再計算位置ではCXで取り出します。遅い位置で保持線を測り、因子のCZで補正します。

4本目が最初に0という条件の下では、局所費用は **143.50から133.00 paid** になります。全3,133,452入力・任意の測定履歴で、出口と符号と作業線の復元が一致しました。現行の `q28` は入口で0ではありません。この10.50 paidを全回路から引くには、借りる線を0にする費用と元の値の復元費を含める必要があります。線をHMRで0にした場合、復元した値に測定結果で制御したZを当てれば、初めの測定符号を清算できます。$n$ 行に借りた場合、追加支出の上限は $0.75n$ paid未満です。[14行の命令列](borrow_schedule.ops) · [等価性と期待費用の原票](receipts/borrow_schedule.json)

`q13,q17,q28` は14行で読まれない3線です。残りの線の値が同じ入力群ごとに3線の状態数を数えました。3線のどの2本を取っても、他の線が全て同じで4状態を区別する入力群が存在します。3本を取る場合は8状態です。したがって、残りの線の値を保ったまま2本を1本へ、または3本を2本へ圧縮する方法は、非線形な符号化を許しても成立しません。入口と出口それぞれで全入力を数え、反例を保存しました。例えば入口で `q17,q28` 以外が一致する入力は324、5,184、82,944、1,327,104です。14行に使うデータの表現自体を変える構成までは排除していません。[全域の衝突と反例](receipts/spectator_packing.json)

入力 $x$ と $4x$ がともに定義域にある783,363組のうち、3線を除いたデータが異なったのは入口・出口とも48組でした。残りのほぼ全組で同じ算術データを共有するため、3線が区別する情報を消去後のデータだけから復元できない例があります。別に、行によって未使用になる線も含めて41区間を検査しました。3区間に復元不能な入力対があり、残りの区間の6,241時点では、1行だけ使う場合のアフィン式、2行以上使う場合のアフィン因子の積と二次式を調べました。4,384入力の指定条件で成立した式は0件でした。[未使用区間と復元候補の原票](receipts/gap_all.json)

## 再現

Python 3.12、NumPy、KickMix 1.0.0、Z3 4.15.3。研究ディレクトリで実行します。`verify_shared.py` は公開Verifierの計算・乱数生成を呼び出し、Windowsで実行できるように作業単位をチェックポイントへ保存します。

```sh
python csa_search.py --receipt receipts/csa_search.json
python csa_search.py --lower-bound --receipt receipts/csa_lower.json
python build_csa.py --search receipts/csa_search.json --out csa36.kmb --ops csa36.ops --receipt receipts/csa_cost.json
python native_compare.py --candidate csa36.kmb --receipt receipts/csa_native.json
python spectator.py --receipt receipts/spectator_packing.json
python spectator.py --turnaround --receipt receipts/csa_turnaround.json
python spectator.py --wire 13 --quadratic --receipt receipts/spectator_q13.json
python spectator.py --wire 17 --quadratic --receipt receipts/spectator_q17.json
python spectator.py --wire 28 --quadratic --receipt receipts/spectator_q28.json
python gap_scan.py --minimum-rows 1 --receipt receipts/gap_all.json
python upper_strip.py --receipt receipts/upper_strip.json
python upper_sat.py --receipt receipts/upper_sat.json
python upper_sat.py --two --receipt receipts/upper_sat_two.json
python borrow_schedule.py --receipt receipts/borrow_schedule.json --ops borrow_schedule.ops
python ../invsqrt36-suffix-carry-20261212/verify_shared.py csa36.kmb verify-csa --workers 6 --tasks-per-worker 16
python check_official_archive.py receipts csa36.kmb ../invsqrt36-conditional-arithmetic-20261212/verify_submission_invsqrt.py
```
