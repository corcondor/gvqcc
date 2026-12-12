# InvSqrt 36Q　q23 の開始キャリーを残さない加算器

原回路の制作者は Syed Asad Ali。[帰属](../invsqrt36-q9-recovery-20261212/NOTICE)と[ライセンス](../invsqrt36-q9-recovery-20261212/LICENSE.txt)を参照。親は [early36.kmb](../invsqrt36-q9-recovery-20261212/projection/early36.kmb)、SHA-256 `49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2`。命令番号は宣言23行を除く0始まりで、右端は含まない。既存の [q10 復元の下限](../invsqrt36-q9-recovery-20261212/joint/BOUNDARY.md)、[完全復元を課した出口の下限](../invsqrt36-q9-recovery-20261212/endpoints/)、[次段の混合座標](../invsqrt36-q9-recovery-20261212/mixed_tail/)とは異なり、まず q10 を親どおりに保って開始キャリーの保持と消去を変更した。

## 実回路の結果

置換範囲は `[17093,17270)`。指定範囲の出口17,389まで次段を実行し、全3,133,452入力・任意の測定結果で全36線、位相、角度、後続で読む古典ビットが一致した。17373で新たに生成される別の q23 は出口で親と一致する。両版を実KMBからNative KickMixでも各768ショット比較した。位相・入力復元・補助線の誤りは全て0。

| 回路 | 期待CCX | 期待CCZ | 期待paid | 期待HMR | 命令数 | 反応深さ |
|---|---:|---:|---:|---:|---:|---:|
| early36 | 1,339.4375 | 30.75 | 1,422.1875 | 1,153.1875 | 20,319 | 1,350 |
| [旧q8を先に消去](seedfree36.kmb) | 1,337.4375 | 33.00 | 1,422.4375 | 1,148.6875 | 20,355 | 1,350 |
| [旧q8を遅く消去](seedfree_deferred36.kmb) | 1,337.4375 | 32.75 | 1,422.1875 | 1,148.6875 | 20,344 | 1,350 |

量子幅36、一般角33と期待T数5.5は共通。削減したCCXと追加のCCZが相殺され、競技用の親は更新しなかった。この2版について公開Verifierは未実行。

[先行消去の等価性と費用](seedfree36.json) ・ [遅延消去の等価性と費用](seedfree_deferred36.json) ・ [Native原票](native-replay.json)

## q23 の代わりに出口の q8 を保持する

17,110に対応する値を \(s=q8,\ a=q20,\ p=q23\) とする。親の最初のキャリーは \(c_0=sa+p(s+a)\)、出口側の q8 はアフィンな戻しの直前で \(z=s+a+p\)。整数入力全域で元の \(p\) を q23 に作る制約を外し、最初の積は \(z\) に直接加える。q23 には一時的に旧 \(s\) を置く。

$$
c_0=a+(z+s)(1+a+z).
$$

したがって、旧 \(s\) が残っている間なら \(c_0\) の測定位相はZ・CZで補正できる。次に旧 \(s=z+a+p\) を測定して消し、\(p\) が元の入力線の1積とアフィン項で表せることを用いて補正する。空いた q23 を後半のキャリー保持に使う。実回路は \(p\) 自体を補正時にも書き戻さない。

第2キャリー \(c_1\) は \(A_1D_1+(1+D_1)c_0\)。旧 \(s\) を先に消す版は \(c_0,c_1\) の測定結果に応じて清算し、期待1.25 paid。遅く消す版は \(c_0\) を先に無料で清算し、\(c_1\) の測定結果が1の履歴でだけ補正用1積とCCZを使い、期待1 paid。先行消去と比べて0.25 paid減る。ほかの3回の条件付きCCZを合わせると、この区間の親と同点になる。

[保持と消去の探索](phase_search.py) ・ [回路生成器](seed_free.py)

## 次段から逆算したマスクと位相

17,110の \(p\) を反転して親の残りを記号実行した。次段で測定される q8・q14 の独立したデータ一致を外すと、最初のキャリーが変わるのは1,370,867入力。次段の積が課すマスクは783,165入力で、うち440,540入力が前者に含まれない。合わせて1,811,407入力で出口データが変わる。残り1,322,045入力でも、元の測定処理を使うと位相係数に差が出る。出口データのマスクだけで中間値を選べない理由がここにある。

新しい配線での \(c_1\) の残留符号について、後半6加算器の終点17,912まで、既知の測定結果で使えるZ・CZの線形包を調べた。6,144入力上で入らなかった。また、17,354・17,374・17,383の各断面で、12,288入力上の後続Z・CZの空間に、その断面の任意の三次式まで足しても入らなかった。調べた3断面では、次段に実在する積を含めて条件付きCCZ1個に置き換える方式を除外できる。この下界は現行の保持状態に対するもの。

[全入力の出口マスクと符号係数](observables.json) ・ [6加算器までの位相検査](next_phase_full_six.json) ・ [3断面の三次上界を許した検査](next_phase_degree.json)

## 後半の加算器へ作業線を広げる

[q6と休止線に混ぜる実験](q6_prefix.py)では、q10を `q6,q13,q29` にXORしてから測定し、q10を新しい作業線に使った。補助区間1つと後半の加算器5段を含む `[16415,17526)` の36Q命令列を生成した。親との差は符号化した4本と、特定した位相係数に限られることを全入力・任意の測定結果で検証した。生成済み部分の差は−3.5 paid。出口の復元・位相清算が残るため、この費用を全回路の削減に含めない。

17,526で正しい q29 は \(1\le x\le63\) の指示関数。符号化した q29 を使う近似復元では差が63入力に限られるが、実際の次の非線形演算で差が観測された。最初のCCXの標的 q7 は26入力で異なり、その種のアフィン整形後は37入力で異なる。したがって、この近似復元をそのまま続けた回路は不採用。

[q10 を次のキャリー因子でマスクして q33 に混ぜる別実験](gauge.py)は、符号化用CCXを1個追加し、5区間の差−3 paidを実ゲート列の入口から17,270まで検証した。残る復元予算は2 paid。元の q10 と q33 の値を別々に後ろで戻すモデルでは、両復元の剰余が二次以下の空間を法として独立であり、データ積だけで最低3個必要だった。

[後半6区間の暫定命令列の原票](q6_prefix_receipt.json) ・ [q33 混合の原票](gauge.json)

q33 を混ぜる版では、q23 と q15 を作る次段に必要なマスクだけを指定した。783,165入力で正しい1積の候補を66個得た。作業線に配置した1候補は、17,429で q23・q15 を含む34本と、後から参照する古典ビットを全域で一致させる。元の q10 と q33 の復元および7個の符号係数が残る。入口からこの出口までの期待paidは親より1少ない。66個すべてを実際の出力座標に入れて8,192合法入力上で調べた。17,389と17,429の両方で、生存線に q10 と q33 の復元方向を加えた商階数は2だった。この位置で両線を復元する方式は最低2 paidを要し、残る符号の費用を除いても親を下回れない。[復元の階数原票](restore_rank.json) ・ [因子探索原票](head_factor.json) ・ [実ゲート列](gauge_head.ops) ・ [出口の差分原票](gauge_head.json)

## 再現

このフォルダから [親の依存関係](../invsqrt36-q9-recovery-20261212/requirements.txt)を使う。生成ファイルは別名に出す。

~~~bash
upstream=../invsqrt36-q9-recovery-20261212
export PYTHONPATH="$upstream/base"
parent="$upstream/projection/early36.kmb"
python phase_search.py "$parent" replay-plan.json
python seed_free.py "$parent" replay-plan.json replay-seedfree.kmb
python seed_free.py "$parent" replay-plan.json replay-deferred.kmb --defer-old
python observables.py "$parent" replay-observables.json
python next_phase.py "$parent" replay-plan.json replay-phase.json 17912 --degree
python q6_prefix.py "$upstream" --collisions > replay-q6.json
python gauge.py "$upstream" replay-gauge.json
mkdir -p replay-head
python head_factor.py "$upstream" replay-head/head_factor.json
python route_gauge_head.py "$upstream" replay-head
python restore_rank.py "$upstream" replay-head/head_factor.json replay-restore-rank.json
~~~
