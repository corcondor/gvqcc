# InvSqrt 36Qの区間をまたぐ3つの実験

原回路の制作者は Syed Asad Ali です。元の帰属と Apache-2.0 の条件を継承しています。[NOTICE](../invsqrt36-free-intermediates-20261212/NOTICE) · [ライセンス](../invsqrt36-free-intermediates-20261212/LICENSE.txt)

所有者が指定した `df5a84c9` の [csa36.kmb](../invsqrt36-expanded-windows-20261212/csa36.kmb) を親にしました。親の期待値は1,425.3125 paidです。独立比較版 `3f13cfd` は1,425.5625 paidです。両版は36量子ビット、一般角回転33回で公開Verifierの両saltを通過しています。[親の原票](../invsqrt36-expanded-windows-20261212/README.md) · [独立比較版の原票](https://github.com/corcondor/gvqcc/tree/3f13cfdcf6302e00a8bbf96069c747cbcdfede7f/research/invsqrt36-csa5-merged-20261212)

最も費用が低い実KMBは [csa_selector36.kmb](csa_selector36.kmb) です。GitHubの交換制御・測定補正を先行CSAの回路へ統合しました。元の36Qと一般角33回、二進の角度テーブル、期待T 5.5を保ちます。期待paidは **1,424.9375**、回転合成込み期待費用は **59,837.51846** です。親から0.375 paidを削減し、反応深さは1,375から1,377、命令数は19,948から20,167に増えます。変更区間を全3,133,452入力・全測定履歴について記号検証し、全36線、補助線、位相、回転条件、後続の古典ビットが一致しました。[統合と記号検証](receipts/combined.json)

公開Verifierは両saltで全入力を64回ずつ検査し、**各200,540,928ショットでPASS**しました。最悪入力716、許容誤差に対する比0.9985689384124458です。記録した583チャンクをsaltごとに別途集計し、区間、集計値、実KMBのハッシュを照合しました。Native KickMixでも新しい実KMB3本を同じシードで768ショットずつ比較し、位相・入力復元・補助線の不一致は0件でした。[default](receipts/default64.json) · [notebook](receipts/notebook64.json) · [チャンク照合](receipts/official_audit.json) · [Native](receipts/native.json)

| 回路 | 期待paid | default費用 | notebook費用 |
|---|---:|---:|---:|
| 指定親 `df5a84c9` | 1,425.3125 | 59,851.04179 | 59,851.05686 |
| 独立比較版 `3f13cfd` | 1,425.5625 | 59,860.05219 | 59,860.00640 |
| 今回の統合版 | **1,424.9375** | **59,837.55626** | **59,837.50656** |

paidは実行するCCX・CCZ・CSWAPの個数です。本記録の命令番号は、KickMixで表示した先頭の宣言23行を除いた0始まりです。区間は右端を含みません。Kaggleへの提出やmainへのマージは行っていません。

## 既存研究から再利用した範囲

`c5b65f5` の `double36.kmb` は交換制御4積、しきい値の共有、測定分岐ごとの復元で0.375 paidを削減しています。これは旧 `flex36` の [19386,19938) を置き換えています。移植元の変更は末尾にあり、今回の親の前半CSAと区間が重なりません。両親の末尾の命令列を照合し、新しい親における [19370,19922) に同じ区間を移植しました。交換網・しきい値列の探索は再実行しませんでした。[移植元の方式と全検証](https://github.com/corcondor/gvqcc/tree/c5b65f5e5a9fac0d9e6eca3bb19951215cfd1312/research/invsqrt36-selector-syndromes-20261212)

`3f13cfd` は内部3行で上位キャリーを2積にする限定探索を実行しました。`df5a84c9` は下位を固定した内部7行の上位計算と、作業線の単純圧縮を検査しました。今回の折り返し実験では順方向と逆方向の積を同時に外し、折り返し後のデータ表現を検査します。中盤の実験では追加の作業線を前提にせず、既存の測定符号を直接与えます。位相実験では `b1403` の測定時刻を確定済みの測定枝ごとに変えます。[3行の既存探索](https://github.com/corcondor/gvqcc/tree/3f13cfdcf6302e00a8bbf96069c747cbcdfede7f/research/invsqrt36-csa5-merged-20261212) · [親の21区間と作業線検査](../invsqrt36-expanded-windows-20261212/README.md) · [b1403の従来の固定順検査](../invsqrt36-measurement-bases-20261212/README.md)

MeuliらのXORとANDからの合成を参照し、データ方向数を積数の下限に使いました。KhattarとGidneyが扱う、ある制御条件でだけ既知になる作業線を、本回路ではキャリーの制御条件で検査しました。AmyとRossの位相と状態の二重性は、値を生成して捨てる枝を対角位相へ置き換える発想に使いました。HMRで生じた符号を持ち越すモデルの背景には、Kornerupらの測定付き計算保存の研究があります。論文の一般的なT費用を、この競技の実行paidに読み替えていません。[XOR–AND回路の合成](https://arxiv.org/abs/1908.01609) · [条件付き作業線](https://quantum-journal.org/papers/q-2025-05-21-1752/) · [位相と状態](https://doi.org/10.1103/PhysRevA.104.052602) · [測定と作業線の再利用](https://quantum-journal.org/papers/q-2025-02-18-1636/)

## 1　CSAと逆向きキャリーの境界をまたぐ修復

折り返しの両側で起きる同じ4積を対応させました。1組以上を選び、順方向だけ、または両側の生成命令を外しました。その回路の後段の生存線を $U$、親の出口が必要とする線を $Y$ とします。

$$
r=\dim((U+Y)/U)
$$

同じ測定履歴では、1 CCXが増やせる独立なデータ方向は1です。従って、出口だけで修復する場合に $r$ は必要積数です。予算 $k$ が $r$ に等しいとき、最初の積から出口の方向を作る必要があります。$k-r=s$ なら、出口方向が出るまでに利用できる余分な方向は高々 $s$ 本です。積で生成した変数を逆順で代入すると、1積につき代数次数は高々1上がります。そのため、最初の出口方向が $2+s$ 次の空間にも現れない案を除外できます。

4,384入力の固定測定履歴で30種類の削除と6つの修復時刻を組み合わせ、146件を検査しました。133件は出口の階数、9件は予算と一致した場合の最初の積の条件で棄却しました。残る4件を、外部10線を共通の値に固定したクラス16,572入力のうち16,384入力で調べました。3組の積を捨てて切断16390で戻す案は、第1の出口方向に必要な次数を満たせず棄却されました。4組を捨てる別の間隔は、検査した条件だけでは候補が残ります。切断16602で補助積を1つに限ると、固定クラスでは次の出口候補31方向のうち30方向が4次以上です。残る1方向では、三次項の因子条件に59,572の因子平面が残りました。後続の必要方向を二次の線形包に緩めた条件でも残るため、実回路の因数分解が成立するかは未判定です。親の中間キャリーを固定したまま上位項だけを再合成する探索とは異なる修復モデルです。測定位相や補助線も戻せる新しい低費用KMBは、この経路からは得られていません。[命令対と階数](receipts/turn_pair.json) · [固定クラスの次数検査](receipts/turn_structured.json) · [補助積1つの因子検査](receipts/turn_hidden_extended.json)

## 2　14加算器のキャリーを生成せずに符号を返す

第2キャリーの測定を $m_2$、第4キャリーの測定を $m_4$ とします。親は $m_2\lor m_4$ の枝で最初の積 $p$ を再生成します。$m_2=1,m_4=0$ の枝で必要なのは、この値が生む符号だけです。再計算した状態を $p+a+k$、対応する制御線を $y$ と書くと、符号の一部は

$$
(p+a+k)(1+y)+by
=p(1+y)+a(1+y)+k(1+y)+by
$$

となります。$p=uv$ を格納せず、最初の項を条件付きCCZで直接実行します。残りは定数、Z、CZで清算します。通常の $m_4=1$ の枝は元の算術と修復を実行します。追加の作業線は不要です。

全14行を実装した [middle_phase36.kmb](middle_phase36.kmb) は全入力と全測定履歴で等価です。期待CCXが3.5減り、期待CCZが3.5増えました。期待HMRは **1,163.4375から1,159.9375** になり、paidは1,425.3125です。実行paidが下がるかを調べるため、次の2行までの無料Z・CZへ残符号を移す検査を実施しました。また、既存の未使用線 `q13,q17,q28` のアフィン結合が $1+y=1$ の入力で0になるかを全域で調べました。該当する方向は14行全てで0本でした。また、隣接13組の符号を後の行の出口で払う方式を9,671入力で検査しました。各組とも、先の行の符号と両行の符号のXORは、その時点で使える三次式の空間に入りませんでした。結果は同じ切断で1個のCCZを使う条件に限ります。[実ゲートと費用](receipts/middle_physical.json) · [後段の補正空間](receipts/phase_middle.json) · [条件付き作業線の全域検査](receipts/conditional_loan.json) · [隣接行の符号の検査](receipts/middle_pair_long.json)

## 3　b1403の測定を枝ごとに移し、他の符号と同時に調べる

`q23` を測る時刻を選び直しました。13336で `b1384=b1388=0` と分かった枝は確率1/4です。この枝では13445以後、元の測定13549までの11個の参照はいずれも実行されません。ガードの二分決定図でこの排他性を確認し、104命令早い13445で測定しました。早い枝と残りの枝でも、最終的な補正が参照する測定ビットは対応する新しいコインと一致します。同じラベルの再測定は、同一履歴で両方が実行されないことを別途検証しました。

[early1403.kmb](early1403.kmb) は全3,133,452入力と全測定履歴で等価です。期待paidは1,425.3125で、早めた作業線の期間にこの枝で削減できる有料命令はありません。候補から外れる反例も記録しています。13336で測ると、後のコインにより旧13440の `CCZ(q23,q8,q20)` が実行される枝があります。測定位相を $f$、この追加符号を $g$ とおき、$f,g,f+g$ を同時に検査しました。固定履歴の4,384入力・33時点では、どの符号も後段の無料Z・CZの和で実現できませんでした。$f+g$ は33時点全てで単一のアフィン因子積でも実現できません。支払い条件の異なる方式や別の補正回路までの下限ではありません。[早期測定の物理検証](receipts/early_1403.json) · [枝別の測定位置](receipts/phase_upstream.json) · [符号の同時検査](receipts/phase_joint.json)

## 再現

Python 3.12、NumPy、KickMix 1.0.0を使いました。このディレクトリで以下を実行します。公開検証は上位の配布Verifierを呼び出し、公開Verifierと同じ検査をチャンクごとに保存します。

```sh
curl -fsSL https://raw.githubusercontent.com/corcondor/gvqcc/c5b65f5e5a9fac0d9e6eca3bb19951215cfd1312/research/invsqrt36-selector-syndromes-20261212/double36.kmb -o double36.kmb
python combine.py double36.kmb --out csa_selector36.kmb --receipt receipts/combined.json
python turn_pair.py --receipt receipts/turn_pair.json
python turn_degree.py receipts/turn_pair.json --fixed-external 16384 --receipt receipts/turn_structured.json
python turn_hidden.py receipts/turn_pair.json --enumerate-kernels --receipt receipts/turn_hidden_extended.json
python temporal_debt.py middle --receipt receipts/phase_middle.json
python middle_pair.py --receipt receipts/middle_pair_long.json
python conditional_loan.py --receipt receipts/conditional_loan.json
python middle_phase_circuit.py --out middle_phase36.kmb --ops middle_phase36.ops --receipt receipts/middle_physical.json
python temporal_debt.py upstream --receipt receipts/phase_upstream.json
python retime_1403.py --out early1403.kmb --ops early1403.ops --receipt receipts/early_1403.json
python joint_1403_phase.py --receipt receipts/phase_joint.json
python ../invsqrt36-suffix-carry-20261212/verify_shared.py csa_selector36.kmb official --workers 6 --tasks-per-worker 16
python check_runs.py --directory official
```
