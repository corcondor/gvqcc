# InvSqrtの残差だけを補正する36Q回路

既存33回転版の算術と入出力を利用し、回転をまとめて生じた誤差を補正する全域KMBを作った。二分岐と三分岐を混在させた補正木は、同じ修復条件の二分岐版に比べて実装の追加paidが871から512に減った。厳密な補正対象を89入力に限定した版は、入力の線形識別子を使うことで、個別比較の12,231 paidから525 paidに減った。ユーザー提供の全域費用60,073.74を下回る構成には届かなかった。

## 実回路と検証

幅は全候補36Q。公式検証器の全合法入力は `1..3,133,452`。新規KMBの検証は各入力1ショットで行った。PASSは位相の許容誤差、入力復元、補助線の全ゼロ復元をすべて満たしたことを表す。精密回転の合成費用込みの値を記載した。

| 回路 | 補正の追加paid | 精密回転 | default費用 | notebook費用 |
|---|---:|---:|---:|---:|
| 既存親 `b0be5e29` | 0 | 33 | 60,091.89 | 60,091.79 |
| 二分岐・可逆逆計算 | 1,742 | 34 | 123,862.20 | 未計測 |
| 二分岐・角度再調整・HMR | 871 | 34 | 92,211.55 | 未計測 |
| 二分岐と三分岐・可逆逆計算 | 1,024 | 34 | 98,013.78 | 未計測 |
| 二分岐と三分岐・角度再調整・HMR | 512 | 34 | 79,352.34 | 79,352.24 |
| 誤り89入力の厳密な識別・HMR | 525 | 34 | 80,854.70 | 80,854.45 |
| 256入力単位の定数近似・HMR | 503 | 34 | 80,062.44 | 80,062.62 |
| #685の32回転版を既存親へ移植 | 226 | 32 | 69,111.43 | 69,111.62 |

親KMBのSHA-256は `b0be5e29e509ef3fdca1c406c3a96380d100991e428f612f15c35718abb9f6d1`。表の親の原票は先行の全域調査のもの。ユーザー提供の60,073.74の版はSHA-256 `8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407` のため、親としての直接測定には用いていない。合成余裕の単位はピコターン（1回転の \(10^{-12}\)）。 [先行の親回路の原票](https://github.com/corcondor/gvqcc/tree/3b821cc2a49700cc184f9b9474a09d55a1906500/research/invsqrt-full-shared-20261212/receipts)

## 既存研究と今回の再利用

- #685の36Q・32回転版は、15本のアフィン条件からなる5個の集合で回転の選択を変更する。選択器の追加は226 CCXで、既存PRの親 `f5d4cad3` では両salt各64ショット、費用69,129.46前後。今回の移植はこの選択器と角度を固定して `b0be5e29` の既存線上で実行した。条件探索をやり直さず、記録した中間線の全域評価でも位相不一致は0、元の選択から切り替わる入力は470だった。二つの条件集合の行空間の共通次元は0〜2。 [選択器の実装と原票](https://github.com/corcondor/gvqcc/blob/3c874a299446a3bed79d7338679f75be9adc8717/research/invsqrt-streamed-phase-20261212/narrow/selector/README.md)
- #685の34Q混合基数回路は790回転、費用322,357.74。#686は全回転のLP再調整を行い738回転、費用303,863.15。#685では三次・四次のチェビシェフ縮約も試している。今回は既存算術の末尾に補正を挿入し、入力のビット二本から得るハミング重みを補正木の三分岐に使った。高基数の桁逐次法も既存のradix-8実装を比較対象とした。 [#685](https://github.com/corcondor/gvqcc/pull/685) [#686](https://github.com/corcondor/gvqcc/pull/686) [radix-8の実測](https://github.com/corcondor/gvqcc/blob/3b821cc2a49700cc184f9b9474a09d55a1906500/research/invsqrt-radix8-exact-residual-20261211/RESULT.md)
- 兄弟の選択を共通値とXOR差分に分ける考え方を、先行の係数表から補正対象の読み出しに適用した。新しい部分は、少数入力にだけ単射な線形写像を使い、補正対象の残りのビットを一つの比較器で検査する構成。 [既存の係数表と回転の共有](https://github.com/corcondor/gvqcc/blob/a4e19f829ce4f1c529350e77ee2f2e790d65e1bd/research/invsqrt-parity-carry-20261212/RESULT_JA.md)

## 補正を許す範囲から木を作る

親の33回転のうち絶対角が最小の二つを選ぶ。31個の位相判定を \(p_j(x)\)、二つの角度を除いた位相誤差を \(e_0(x)\) とする。最後の選択 \(q(x)\) に角度 \(\theta\) を置き、残差を \(e(x)=e_0(x)+\sum_j w_jp_j(x)+\theta q(x)\) とする。合法な補正の集合を全入力で求める。

\[
A(x)=\{d\in\{0,\delta_+,\delta_-\}\mid |e(x)+d|\le t(x)-m\},\qquad
t(x)=2^{-24}/\sqrt{x}.
\]

あるアドレスに集約した入力群で \(\bigcap A(x)=\varnothing\) なら、そのアドレスには識別用のパリティを追加する。十分なら集合の交差を子へ渡す。同じアドレスで複数の補正が合法なら、木が短くなる選択を使える。最後に回路を固定し、全入力の最小絶対余裕 \(m\) を最大化するように角度を再調整する。

三分岐は二本のビット \(u,v\) の重み \(u+v=0,1,2\) で行う。中枝では \(01,10\) の各後続アドレスについて許容集合を交差する。全部が非空の場合だけ枝をまとめ、\(u\oplus v\) をCNOTで作って使う。外枝まで交差が可能な場合はパリティのみで二つにまとめる。コンパイラは各ノードで二分岐と三分岐の候補を比較し、生成したKMBの幅、CCX、HMR、位相余裕で比較した。最良の混在木には三分岐が65個あり、合法な補正を許したため補正がかかる入力は1,452,100。二分岐対照も同じ補正の許容条件。厳密に89入力だけを変更する構成は次節のものを使う。

均等な木で、各段の試行費用が \(r\) に比例し、一経路を通るというモデルなら \(T(r)\propto r\ln N/\ln r\)。連続な \(r>1\) で微分すると \((\ln r-1)/(\ln r)^2\) に比例し、最小は \(r=e\)。量子回路では全ての枝の制御ゲートが残る。今回の二進と三進の選択はこの連続モデルを目安にし、実際の費用は枝が共有できる条件と、作業線の復元を含めて評価した。

## 89入力に限定する

固定した32回転候補では89入力が許容誤差を超えた。元の `q31` の判定だけを逆にして治るのは46入力で、43入力は残った。89入力を個別に22ビット比較する場合と共通比較器を使う場合を、同じ角度 \(\pm3.5\) ピコターンで比較した。

入力に可逆な線形基底変換を掛けて \((a,z)\) を得る。\(a\) は補正対象内で単射な9ビットの識別子で、\(z\) は13ビット。各解決済み識別子について期待する \(D(a)\)、正負のフラグ \(v_+(a),v_-(a)\) を表に入れる。他のアドレスでは両フラグは0。必要な二つの述語は

\[
f_\pm(x)=v_\pm(a)\,[z\oplus D(a)=0].
\]

各登録アドレスで可逆な座標 \((a,z)\) によって元の入力が一意に定まるため、補正の偽陽性は起きない。表は \(a\) だけを参照し、出力語を \(z\) とフラグへXORする。共通接頭辞の選択線を保持し、右枝の選択線に親の値をXORして左枝を得る。比較を消した後、同じ表を再度XORし、基底変換を逆順に適用する。\(z\) の汚れはこの順で厳密に戻る。

HMRは \(y=ab\) を消す際に結果 \(m_b\) に応じて残す \((-1)^{m_b ab}\) を、その時点で生存する \(a,b\) への条件付きCZで相殺する。\(y\) は消去後に他の枝の作業線に回す。22本の入力・14本の作業線で、表の選択線、二本の符号線、一つの比較器のフラグを順に再利用する。89入力の独立比較は回路生成器のカウントでHMR込み12,231 paid。共通比較は1,050 CCXの可逆版と525 CCX・525 HMRの測定版になった。測定版は両saltで検査した。

共有読み出しのpaidは、第一段と葉を除いた、空でない接頭辞一つに対してCCX一回。枝が二つなら親とのXORで選択線を反転し、最後にHMRで消す。接頭辞数を \(I\)、比較器が見るビット数を \(\ell\ge2\) とする今回の配線では、表の往復は \(2I\) paid。比較フラグの計算と符号補正への再計算が \((\ell-1)+(\ell-2)\) paid、正負の位相マーカーが2 paid。合計は \(2I+2\ell-1\) で、厳密版は \(I=250,\ \ell=13\) だった。

## テイラーとチェビシェフから区間の補正を選ぶ

89入力の周囲を連続した16、27、32、64、81、128入力の整列区間に分け、区間の全点で許容誤差を判定した。128入力幅では、区間ごとの定数は89区間すべてで0.25ピコターン以上の余裕を持てた。既存位相の割線を差し引いたテイラー1次と2次ではそれぞれ84と82。チェビシェフ基底で残差に対する最悪誤差を最適化した1次と2次はともに89。テイラーで近似した対象は \(x^{-1/2}\) であり、その誤差上界は既存回路の区間内の離散的な位相変化を覆わないため、全点を検査した。 [全区間の原票](receipts/local_models.json)

この比較に従い、実回路には低次数のうち定数を残した。幅256のうち補正が必要な88区間について、正負別に全点の許容角度の区間を交差し、共通角 \(+2.40489714,-3.25589307\) ピコターンを選んだ。下位8ビットを比較から外せるため、共通比較は5ビットになり、525から503 paidへ減った。合法な入力も含めて22,528点に補正がかかる。幅512では一方の符号の区間交差が空だった。

## 60,073.74までの差

32回転のまま一個の自由な選択器を足す場合を別に調べた。各合法区間が重なる条件 \(-\theta+2m\le2\min_x t(x)\) の下では、二つの位相選択の和集合が一つの区間になる。この条件で選択器に任意の入力関数を許しても、今回固定した31本の回転判定で得た最小余裕のLP上限は9.026737ピコターン。既存親の平均1,432.25 paid・4.5 Tと公式の合成式を代入すると、60,073.74に収まる追加予算は平均13.57 Toffoli相当だった。制約を落としたLPでは34.381499ピコターンが出るが、二択の間に穴ができ、元の二択に評価を戻すと最小余裕は−16.303199。これは重なり条件のある32回転モデルの予算であり、既存算術や判定線を作り替える方法には適用していない。

## 再現

`plans/` は角度、分岐、補正先を記録し、`kmb/` は生成済み回路、`receipts/` は生成と検証の原票。`SHA256SUMS` で全KMBのSHA-256を照合できる。親は上記SHAのKMB、VerifierはSHA-256 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a` の大会版を指定する。Python 3.12、KickMix 1.0.0、NumPy 2.5.5、SciPy 1.16.1を使用した。

`sh
python -m pip install kickmix==1.0.0 numpy==2.5.5 scipy==1.16.1
export OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS

# 保存した計画からKMBを再生成
python residual_tree.py emit "$parent" plans/refit.json mixed /tmp/mixed.refit.hmr.kmb --measured
python exact_lookup.py emit "$parent" plans/exact.json /tmp/exact.hmr.kmb
python exact_lookup.py emit "$parent" plans/widened.json /tmp/widened.hmr.kmb

# 全入力の元の位相、回転判定ビット、許容誤差を再抽出して計画を作る
mkdir -p out
python capture.py "$parent" "$verifier" out/trace
python phase_fit.py out/trace out/budget.json --profiles out/one_sided.json
python residual_tree.py search out/trace plans/budget.json plans/one_sided.json out/trees.json
python residual_tree.py refit out/trace out/trees.json out/refit.json
python residual_tree.py strict out/trace plans/budget.json out/strict.json
python exact_lookup.py search out/trace plans/budget.json out/exact.json
python exact_lookup.py search out/trace plans/budget.json out/widened.json --ignored-low-bits 8
python local_models.py out/trace plans/budget.json out/local_models.json

# #685から移植した32回転版。元の生成器と計画のSHAは fuse_donor.py が確認
donor_dir=research/invsqrt-streamed-phase-20261212/narrow/selector
gh api -H 'Accept: application/vnd.github.raw+json' \
  "repos/corcondor/gvqcc/contents/$donor_dir/emit.py?ref=3c874a299446a3bed79d7338679f75be9adc8717" > out/donor_emit.py
gh api -H 'Accept: application/vnd.github.raw+json' \
  "repos/corcondor/gvqcc/contents/$donor_dir/winr.json?ref=3c874a299446a3bed79d7338679f75be9adc8717" > out/donor_plan.json
python fuse_donor.py "$parent" out/donor_emit.py out/donor_plan.json /tmp/donor.b0be.kmb

# 下の2コマンドを検証対象KMBごとに実行
python "$verifier" kmb/mixed.refit.hmr.kmb --shots-per-x 1 --batch-size 6132 --max-workers 1
python "$verifier" kmb/mixed.refit.hmr.kmb --shots-per-x 1 --batch-size 6132 --max-workers 1 --salt notebook-verification
`
