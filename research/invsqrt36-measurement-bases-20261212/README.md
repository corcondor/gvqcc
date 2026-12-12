# InvSqrt 36Q の既存改良を統合し、測定位相の因子探索を絞る

原回路の制作者は **Syed Asad Ali** です。派生元とライセンスは [NOTICE](NOTICE) に記載しています。

[統合回路](merged36.kmb) は36量子ビット、一般角33回、期待1,427.5625 paidです。回転合成を含む期待費用は **59,932.01846** です。公開版 `path36` に、先行する別研究の14加算区間と `q7` の条件付き復元を取り込みました。費用の純減1/8 paidは `q7` の変更によります。14区間の置換は命令数と反応深さを減らします。

| 回路 | 量子ビット | 一般角 | 期待paid | 合成込み期待費用 | 命令数 | 反応深さ |
|---|---:|---:|---:|---:|---:|---:|
| 共通親 `rank36` | 36 | 33 | 1,429.7500 | 60,010.76846 | 21,925 | 1,522 |
| 測定で算術を選ぶ `path36` | 36 | 33 | 1,427.6875 | 59,936.51846 | 22,083 | 1,526 |
| `q7` を必要な測定枝で復元する `joint14` | 36 | 33 | 1,429.6250 | 60,006.26846 | 19,406 | 1,369 |
| 今回の統合版 `merged36` | 36 | 33 | **1,427.5625** | **59,932.01846** | **19,564** | **1,373** |

`paid` は実行されるCCX、CCZ、CSWAPの合計です。古典分岐を二分決定図で追い、各ゲートの実行確率を足して期待値を求めました。回転合成には公開版の検証原票と同じ許容誤差を使いました。新回路のSHA-256は `9ecdd13be756350146d2cdfab4092775179b9fe8488ead063d64031e3c2534f0` です。[統合の記号検証と期待値](receipts/merged-symbolic.json) · [path36の公開記録](https://github.com/corcondor/gvqcc/tree/8d8824df57fb8d9d074f1f367a46c7482a13c5d6/research/invsqrt36-conditional-arithmetic-20261212) · [joint14の公開記録](https://github.com/corcondor/gvqcc/tree/66f419dd2e12d405a585dfdc520ec4f457f81d07/research/invsqrt36-guarded-recovery-20261212)

## 統合の検証

時点は先頭23宣言を除いた0始まりの命令番号です。共通親に対して `joint14` の全変更は `[9235,15536)` の15区間にあります。`path36` の変更は `[15690,15974)` と `[19502,19955)` です。親と各派生回路の命令列を照合したうえで、`joint14` の15区間だけを `path36` に移植しました。

全3,133,452入力と記号化した測定結果に対し、各区間の出口で36本の値と符号位相が一致しました。変更で値の変わる古典ビットに後続命令からの参照がないことも確認しました。回転命令列は同一です。記号検証は `path36` との等価性を確認しています。[生成器](merge_edits.py) · [原票](receipts/merged-symbolic.json)

公開検証器で全3,133,452入力を各64ショット検査し、両saltともPASSしました。入力の復元、補助線の初期化、位相の許容誤差の検査で失敗は0件です。最悪入力は716で、誤差は許容値の99.85689384%でした。回転合成の許容精度は親と一致しました。

| salt | 統合版の検証ショット数 | 平均実行paid | `path36` の実測費用 | 統合版の実測費用 |
|---|---:|---:|---:|---:|
| default | 200,540,928 | 1,427.56321 | 59,936.48369 | [59,932.04032](receipts/default64.json) |
| notebook | 200,540,928 | 1,427.56228 | 59,936.53583 | [59,932.00669](receipts/notebook64.json) |

Windowsでは公開検証器の同じチャンク処理を別プロセスで並列実行しました。先頭10,752入力を64回ずつ検査する照合では、直接実行と並列実行の原票が完全に一致しました。[直接実行の原票](receipts/official-smoke.json) · [並列実行の原票](receipts/spawn-smoke.json)

## 公開済みのCCZ探索を、因子が張る空間で解き直す

後半の `b1986` は、量子線を測定して初期化するHMRに伴う符号の補正です。公開版の15本の一次座標から、全3,133,452入力を重複のない512語にまとめました。二元体上の加算をXOR、乗算をANDとします。無料の符号補正を張る二次以下の評価列空間を $D_2$、目標符号を $t$ とします。

まず一次因子 $a$ を固定します。$t$ が $D_2$ と列 $a x_i x_j$ の線形包に入るかを消去法で判定します。これは1回のCCZを $abc$ として計算するための必要条件です。15本から作れる32,767本の非零因子のうち、公開記録と同じ269本が通過しました。[公開版の探索条件](https://github.com/corcondor/gvqcc/blob/8d8824df57fb8d9d074f1f367a46c7482a13c5d6/research/invsqrt36-conditional-arithmetic-20261212/late/README.md)

積の三次成分は、因子が張る3次元空間の基底を選び直しても同じです。例えば $(a+b)bc=abc+bc$ なので、基底の一つを他の因子とのXORに変えたときの差分は二次以下です。交換とこの操作で二元体上の任意の基底変換ができます。目標が $D_2$ の外にあるため、解の因子は一次部が独立です。その3次元空間の非零7方向はすべて先の一次因子検査を通ります。269方向の集合に含まれる3次元空間を列挙し、空間ごとに一基底だけ正確に検査すれば、対象の15座標を使う全解が得られます。

| 検査 | 数 |
|---|---:|
| 非零一次因子 | 32,767 |
| 線形方程式を満たす一次因子 | 269 |
| 通過方向だけで構成できる2次元空間 | 1,670 |
| 積を検査する3次元空間 | 384 |
| 目標符号を実現する3次元空間 | 384 |

269本の全三つ組は3,208,094組です。384は三次積の適合判定を実行した件数です。実行時間には先行する一次因子の検査も含まれます。公開版が採用したマスク `(120,1310,9910)` も再現しました。統合版のpaid差は公開回路の区間統合によります。[探索器](factor_planes.py) · [原票](receipts/published-factors.json)

## 中間値を変えたときの反例

`b1403` の元の符号補正を外すため、退役する積 $t$ をキャリー生成で借りました。最初のキャリーの制御を $a,F$ とすると、親回路の到達列で $at=t$ が成立します。親のCCXを、$F$ の代わりに $v=F+t$ を制御に使う形へ変更しました。$q_{23}$ を $t$ の状態から更新すると第1キャリーは $s_1=t+a(F+t)=aF$ です。第3キャリーまでを全3,133,452入力、元のHMR結果を0に固定した枝で検査しました。三つのキャリーは一致しました。元の符号は $u=a+F+t$ と $v$ が共存する時点で $t=uv+v+s_1$ と書けます。[全域比較](receipts/carry-joint-full.json)

変更した `q6` と `q9` を返すため、キャリーの残る二つの時点で測定の順序と残すXORを変えました。28,549入力から作った必要条件で、測定後の値の復元とZ・CZによる符号補償を同時に満たす組は0でした。先に1積で値を戻す形でも、168および6通りの測定基底で、少なくとも一つの符号が無料補正の空間外に残りました。`path36` の後段すべての時点から無料補正を選べる緩和も含みます。この制限の外で構成できる回路は未判定です。[測定後に復元する探索](receipts/carry-early-future.json) · [測定前に復元する探索](receipts/carry-paid-first.json) · [先行の固定算術の下限](https://github.com/corcondor/gvqcc/tree/906fbcea6328e7d40efa52ba8f8bf4f875655f0f/research/invsqrt-reverse-phase-dp-20261212/sign_certificate)

15座標のCCZ探索をこの箇所でも試しました。既存の補助積が生きている時点では32,767候補から97方向が残り、元の `q7 q24 q26` の積を再発見しました。補助積を外した時点と、変更後に `F+t` を測定した時点では、どちらも15座標から作る三次式の線形包に目標が入りませんでした。[対照試験](receipts/factors-known.json) · [補助積を外した試験](receipts/factors-fixed.json) · [測定位置を変えた試験](receipts/factors-changed.json)

後半では、`b1986` と `b2009` の両方の測定結果を得た後にCCZを共有できるかを調べました。14,070入力で、2回目のHMR直後、次の非線形データ更新後、既存のCCZ直前の3時点を検査しました。どの時点でも、`b1986` の符号も両符号のXORも、任意の三次式と利用可能な全後段Z・CZの和に入りませんでした。原票には、全候補列のXORが0で目標だけ1になる入力集合を記録しました。この検査では2回目のHMRまでのデータ経路と測定時点を固定しています。[検査コード](joint_late_sign.py) · [反例入力と原票](receipts/joint-late-sign.json)

初期の `U'` と `V'` の調査も原票に保存しました。親 `rank36` の算術を固定して生存線のXORと測定順を変えた6通りでは、両方を無料で消去できる組は0でした。[探索原票](receipts/temporal-orders.json)

一時的なANDの測定消去と、その時点で空いている作業線の使い方は、次の文献を参照しました。今回の探索と統合はInvSqrtの到達語とゲート費用を用いています。[Gidneyの測定消去](https://arxiv.org/abs/1709.06648) · [条件付きで初期化済みの作業線](https://arxiv.org/abs/2407.17966)

## 再現手順

Python 3.12.10、NumPy 2.5.5、KickMix 1.0.0を使用しました。アサーションを有効にしてください。このディレクトリで、固定コミットの `joint14.kmb` を取得して以下を実行します。[移植元KMB](https://github.com/corcondor/gvqcc/blob/66f419dd2e12d405a585dfdc520ec4f457f81d07/research/invsqrt36-guarded-recovery-20261212/joint14.kmb)

```bash
P=../invsqrt36-conditional-arithmetic-20261212
curl -fsSL https://raw.githubusercontent.com/corcondor/gvqcc/66f419dd2e12d405a585dfdc520ec4f457f81d07/research/invsqrt36-guarded-recovery-20261212/joint14.kmb -o joint14.kmb
python merge_edits.py "$P/rank36.kmb" "$P/path36.kmb" joint14.kmb regenerated.kmb regenerated.json
cmp merged36.kmb regenerated.kmb
sha256sum -c CIRCUITS.sha256
python published_factors.py "$P/rank36.kmb" factors.json
python carry_joint.py "$P/rank36.kmb" carry.json --full-domain
python carry_paid_first.py "$P/rank36.kmb" "$P/path36.kmb" paid_first.json
python joint_late_sign.py "$P/path36.kmb" late_sign.json
python factor_sieve.py "$P/rank36.kmb" changed.json --case changed --samples 24576
```

公開検証器を直接実行する場合は次のとおりです。Windowsの `verify_spawn.py` は公開検証器の計算と集計をそのまま使い、チャンクを別プロセスに割り当てる部分だけを置き換えます。

```bash
python "$P/verify_submission_invsqrt.py" merged36.kmb --shots-per-x 64 --batch-size 5376 --max-workers 8
python "$P/verify_submission_invsqrt.py" merged36.kmb --shots-per-x 64 --batch-size 5376 --max-workers 8 --salt notebook
python verify_spawn.py merged36.kmb default64.json --workers 8
python verify_spawn.py merged36.kmb notebook64.json --workers 8 --salt notebook
```
