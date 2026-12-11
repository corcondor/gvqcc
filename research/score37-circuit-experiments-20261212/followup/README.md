# Kaggle受理版を基準にした採点費用の追試

受理済みの提出 `59633099`（33.70924点）の回収ZIPと、回路・係数のSHA-256を照合した。InvSqrtは `b0be5e29` の36Q版。Chemistryの比較親は `ab77197` の15バンク版で、公式費用は242,778,329.13。 [提出時のハッシュと公式原票](accepted-baseline.json)

## Chemistryのランク削減

7ビットのANGLEを使い、9個の各ブロックで因子の列を45から44に減らした。各ブロックの既存45方向と最小特異値側4方向を評価し、落とす方向を決めた。現行の採点式では、405Qで有料ゲートが12,792から12,711へ減る。親より費用を下げるには \(\lambda_{\mathrm{eff}}<47.16014983\) と両残差0.020以下が同時に必要になる。 [公式の費用計算](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/dfthcsos/verify.py)

| 係数 | 一体残差 | 二体残差 | 評価式の費用 |
| --- | ---: | ---: | ---: |
| 受理時の45列 | 0.02000000未満 | 0.02000000未満 | 242,778,329.13 |
| 44列への射影 | 0.02034780 | 0.02134285 | 245,143,106.12 |
| 44列、再フィットの二体残差最小 | 0.02000000未満 | 0.02087592 | 245,319,805.29 |
| 44列、再フィットの費用最小 | 0.02000000未満 | 0.02092792 | 243,021,925.46 |

44列化で生じた係数の密化は、全ブロックの直交回転で緩和した。公式検証器が使う恒等項を \(o_r\)、二体係数を \(W_r\) とすると、\(W_r o_r\) と \(\lVert o_r\rVert_2\) を親と一致させることで、一体行列とSOSギャップを維持できる。その制約を満たす方向だけで二体残差を再フィットした。表の44列は復号済みの固定ANGLE語による数値評価。二体残差は基準を超え、公式全ショットへの採用候補は生じなかった。任意の正半定値因子を許すランク396の下界は0.004321で、ランク44一般の不可能性は示していない。 [探索原票](screen-results.json) · [再フィット原票](rank44-invariant.json)

元の45列でも、疎性と一体行列、ギャップを保存する方向を調べた。二体残差の制約に沿うLCUノルムの勾配は数値精度内のゼロだった。恒等係数単独と既存ブロック内の直交回転も比較し、採点表示を動かす削減はなかった。 [45列の探索原票](screen-results.json)

## InvSqrtの有料ゲート

受理時の36Q版は、公式の両saltで各200,540,928ショットPASS。既定saltで平均1,432.24974 Toffoli、採点費用60,091.76303。アフィン座標で有料ゲート3,793組を照合し、置換0件。測定後のT補正は32,768件の測定履歴で符号を照合し、対象の5箇所すべてで36量子線のアフィン階数が36だった。各箇所の空き線を仮定した位相補正と、複数時点に分散した二次補正はいずれも削減に結び付かなかった。 [ゲート探索と位相補正の原票](screen-results.json)

新規KMB、公式費用の更新、Kaggleへの新規提出はない。

## 44列化の再現

受理時のChemistryディレクトリは [SHA-256](accepted-baseline.json) で固定する。公式検証器とPython 3.12、NumPy、SciPyを使用する。

```sh
python src/chem_rank_drop.py PARENT rank44 OFFICIAL
python src/chem_pair_norm.py rank44/rank44-seed.npz rank44/rotated.npz --sweeps 4
python src/chem_pair_norm.py rank44/rotated.npz rank44/swept.npz --sweeps 10
python src/chem_rank_invariant.py PARENT rank44/swept.npz fitted OFFICIAL --whiten --iterations 30
```
