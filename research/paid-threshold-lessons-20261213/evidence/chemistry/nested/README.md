# 第2バンクの32積削除後の再合成

片道3,185 paidの回路の第2バンクについて、合法入力の正逆2,438遷移を解析しました。前段32積を削ったとき、既存形式で再計算する終端123積を残す構成の追加予算は31 paidです。今回、削減を実証する実回路は得られませんでした。

## 24の出力方向を共同で生成する条件

前段を削った後の生存アフィン関数の空間を \(V\)、その二次式の空間を \(D_2(V)\) とします。必要な出口関数 \(Y\) は \(D_2(V)\) に対して24方向の階数を持ちます。

既存の前段積に対応する関数から共有中間値集合 \(H\) を選ぶ場合、全ての出口を生成するための緩和条件は次の式です。

\[
\langle Y\rangle \subseteq D_2(V) + \langle h v : h\in H, v\in V\rangle +
\langle h h' : h,h'\in H\rangle.
\]

各反例から、選択された関数空間を消し、目的関数を検出する双対ベクトルを消去法で求めました。そのベクトルを検出できる候補を一つ以上選択する制約を論理充足判定に加えました。32個の既存関数から選ぶ場合、22個以下での解はありません。23個の集合について上記の線形包含が成立しました。この結果は、既存関数を共有中間値とする緩和モデルの最小値です。再合成任意の下界を与えるものではありません。

## 新しい積を含む探索

315個の生存アフィン形から作る重複を除いた49,360個の積を新しい中間値の候補にしました。32個の既存中間値も比較に入れました。各中間値に任意の生存アフィン式を掛け、追加の出力1積が生成できる必要方向を2,438遷移で調べました。既存終端積を再配分するモデルと、二次式を全て無料で追加できる緩和モデルのいずれでも、49,392候補から直接の必要方向を生成できませんでした。複数ゲートの出力を打ち消す回路や、新規中間値同士の積はこの除外に含まれません。

次に、候補ゲートを \(a b c\) として、まず \(a=0\) の全遷移で必要関数がゼロになる条件を消去法で検査しました。315個の \(a\) について正負両方を許すと、630通りのうち624通りは \(b,c\) に関係なく除外されました。残る6通りについて、\(b\) を二つの生存基底関数の排他的論理和として実際に生成した15,142個の中間積を検査しました。任意の生存アフィン式 \(c\) を許しましたが、必要方向は0個でした。

さらに6通りの残存した \(a\) を対象に、任意のアフィン式 \(b,c\) の合成を、差が出た入力を逐次加える論理充足判定で試しました。制限内で解や完全な除外証明は得られませんでした。この試験のうち、途中終了した候補を不成立として集計していません。

## 変更した終端の境界

前段の積を省いたときに使える出力方向を、既存の終端ゲートが使う24方向から、選択線・作業線・後続測定の条件を乱さない全33方向へ広げました。82個全ての前段積は、それぞれ単独で省いた場合にこの境界でデータ修正を表現でき、補助線の出口値も保持します。位相補正や修正回路の実装費用は別途必要です。

74集合を評価した結果、全修正を残存信号の二次式で表せたのは8積の削除集合1組です。その集合でも独立な修正方向は24です。全82積を削る集合では、二次式の外側に30方向が残ります。

## 再現

作業ルートで Python 3.12、NumPy、KickMix、Python-SAT と GCC を使用します。既存の作業定義から同じ2,438遷移を作るには、次の手順を実行します。

~~~powershell
$env:PYTHONPATH='work/chemistry13;work/chemistry-3185;work/chemistry-3185-absorb;work/chemistry-3185-wide'
gcc -O3 -shared work/chemistry-3185-nested/cover_core.c -o work/chemistry-3185-nested/cover_core.dll
python work/chemistry-3185-nested/experiment.py --family atoms
python work/chemistry-3185-nested/cover.py --family atoms
python work/chemistry-3185-nested/experiment.py --family atoms --quadratic-relaxation
python work/chemistry-3185-nested/cover.py --family atoms --quadratic-relaxation
python work/chemistry-3185-nested/handle_sat.py --budget 22
python work/chemistry-3185-nested/handle_sat.py --budget 23
python work/chemistry-3185-nested/full_cut.py
python work/chemistry-3185-nested/mask_kernel.py
python work/chemistry-3185-nested/cover.py --family masked
python work/chemistry-3185-nested/factor_sat.py --rounds 10 --conflicts 3500
~~~

判定と対象の数は各コマンドが作る JSON 原票に記録されます。
