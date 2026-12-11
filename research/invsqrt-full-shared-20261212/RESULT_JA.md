# InvSqrtの係数表と位相回路の全域統合

35Qで、生の22ビット入力から正規化、係数の読み出し、位相付与、逆計算までを1本の回路に組みました。入力域は大会の全合法入力 `1..3,133,452` です。最小費用の構成でも既存36Q版の費用を上回ります。前回の2区間版で得た5.10%の削減は、全域では再現しませんでした。 [前回の2区間に限った比較](https://github.com/corcondor/gvqcc/blob/a4e19f829ce4f1c529350e77ee2f2e790d65e1bd/research/invsqrt-parity-carry-20261212/RESULT_JA.md)

## 全入力での費用比較

`paid` は1実行当たりのToffoli相当ゲート数です。精密回転は公式検証器が合成費用を課す回転の数です。

| 回路 | 幅 | 平均paid | 精密回転 | 回転合成込みの全域費用 |
|---|---:|---:|---:|---:|
| 既存36Q、default | 36Q | 1,432.254 | 33 | 60,091.89 |
| 既存36Q、notebook-verification | 36Q | 1,432.252 | 33 | 60,091.79 |
| 一次近似の全域初版 | 35Q | 224,292 | 2,245 | 8,478,062.45 |
| 一次近似の複数行読み出し版 | 35Q | 118,884 | 1,155 | 4,478,514.55 |
| 二次近似の高精度版 | 35Q | 51,982 | 2,541 | 2,494,283.06 |
| 二次近似の係数精度を削減 | 35Q | 36,476 | 2,055 | 1,833,073.19 |
| 二次近似の最小費用版 | **35Q** | **31,166** | **1,857** | **1,592,283.42** |

最小費用版は両saltで全入力が通過し、位相・入力・作業線の誤りは0件です。位相誤差の最大値は許容値の81.83%で、公式検証器が記録した入力は `x=63,616` です。費用は両saltで同じで、既存36Q版の約26.50倍です。

最小費用版の31,166 paidのうち、表を読む処理が13,148、表を戻す処理が13,148、位相の処理が4,532、正規化とその逆計算が338です。表の往復は全paidの84.37%を占めます。仮に表の費用をすべて除いても4,870 paidが残ります。既存版を下回るために35Qで使える総Toffoli換算は1,716.91未満です。この回路構成では、表の読み出しだけを削っても逆転できません。

係数の精度をさらに下げた別版は35,058 paid、精密回転2,029回でしたが、合成込み費用はdefaultで1,838,894.55かかりました。位相誤差の最大値が許容値の99.76%に近づき、残りの誤差予算が小さくなったためです。係数精度の選択には全域の合成費用を使いました。

## 位相誤差と費用の判定方法

公式検証器のSHA-256は `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a` です。同じ検証器の64ビット整数単位で位相を比較し、入力と作業線の復元を検査しました。合成費用には、全入力で最も小さい誤差余裕、精密回転の実行数、実行paid、Tゲート数、幅を使っています。

最小費用版と既存36Q版は、公式検証器をそのまま用いた全入力各1回の実行を両saltで通過しました。新規回路には測定、リセット、古典条件がありません。`verify_deterministic.py` は許可した決定的な命令以外を拒否し、公式の入力列が全入力の64反復であることを確認します。各saltで1周期をNative KickMixに実行し、同じ入力の残り63回にはその厳密に同じ結果を適用します。各saltの実再生数は3,133,452件、集計の対象は200,540,928件です。64回すべてを別々に再生する標準実行は行っていません。最小費用版の全域費用は2つの方法で一致しました。

## 回路の構成

最初の版は、4のべきで正規化した入力を細かい区間に分け、一次式の2係数を共用の表から読みます。二次版は区間を広げ、曲率を二次項で処理します。二次項の平方を引く表は中心に対する対称性を使うため、符号を除いたアドレスで読めます。中心からの距離を `d` とすると、三次項のうち `3h²d/4` に比例する分を一次係数に移します。`h` は区間の半幅です。これにより三次項の残差をチェビシェフ多項式の形に抑えます。

正規化の後は `m = x << (2s)` を22本に、シフト量 `s = 10 − floor(log₄ x)` を4本に保持し、残り9本を係数と作業線に使います。`m` の下位 `2s` ビットは0です。幅 `w` の位相用の語を `2^s` 倍する段では、シフト量のビット `j` ごとに `d = 2^j` を加えます。それ以前のシフト量は `min(d−1, 10−d)` 以下です。したがってシフトが有効なときは、触れる入力線を既知の0の範囲に収められます。シフト量ごとに別の回転を置く必要がなく、返却した借用線の位相は全段でまとめて相殺します。

係数表では、兄弟の共通語を一度書き、異なる部分をXORします。選択した接頭辞の入力ビットを0にして後続表の作業線に使う方式も生成し、最少の有料ゲートになるものを表ごとに選びます。選択されない枝では出力への操作を無効にし、作業線への操作と逆操作を対にします。同角度で位相に寄与するビットは、2区間版と同じ多数決による桁上がりとパリティを使ってまとめます。

二次版の区間を13ビットから14ビットに広げ、平方表の入力を11ビットにした比較では、数値モデルが88入力で許容誤差を超えました。最初に保存した最大誤差の入力は `x=1,048,576` で、許容誤差の1.1176758倍です。平方表を12ビットにするとモデルの誤りは0になりましたが、実KMBのpaidは採用した13ビット構成より増えました。

## 再現と保存

`invsqrt-35q.kmb` が今回の最小費用版です。`controls.tar.zst` に比較用の実KMBを収録しています。`receipts` に生成時の費用内訳、公式検証器の原票、試した係数精度と幅を保存しています。`SHA256SUMS` は配布物と各実KMBのSHA-256です。既存36Q版の比較対象はSHA-256 `b0be5e29e509ef3fdca1c406c3a96380d100991e428f612f15c35718abb9f6d1` です。

リポジトリのルートで、Python 3.12、KickMix 1.0.0、NumPy 2.5.5、Lean 4.35.0を使います。`$verifier` は上記のSHAと一致する公式検証器のパスです。`Normalize.lean` はシフト時の借用範囲の境界と、汚れた表の読み出しから既存値を消すXOR恒等式を確認します。

```sh
dir=research/invsqrt-full-shared-20261212
python -m pip install kickmix==1.0.0 numpy==2.5.5
python "$dir/quadratic.py" out/shared --square-address 9 --residue-bits 13 \
  --precision 27 38 9 --base-width 3 --square-width 5 --quad-width 3 --guarded
python "$dir/verify_deterministic.py" "$verifier" out/shared/invsqrt.kmb out/shared/default.json
python "$dir/verify_deterministic.py" "$verifier" out/shared/invsqrt.kmb out/shared/notebook.json \
  --salt notebook-verification
python "$verifier" out/shared/invsqrt.kmb --shots-per-x 1 --max-workers 1 --batch-size 6132
python "$verifier" out/shared/invsqrt.kmb --shots-per-x 1 --max-workers 1 --batch-size 6132 \
  --salt notebook-verification
elan run leanprover/lean4:v4.35.0 lean -j1 -DwarningAsError=true "$dir/Normalize.lean"
mkdir -p out/archive
cp "$dir/controls.tar.zst" "$dir/invsqrt-35q.kmb" "$dir/SHA256SUMS" out/archive/
(cd out/archive && zstd -dc controls.tar.zst | tar -xf - && sha256sum -c SHA256SUMS)
```

比較用の初版は `python "$dir/full_shared.py" out/affine --direct-route`、二次の高精度版は `python "$dir/quadratic.py" out/quadratic --square-address 9 --base-width 3` で生成できます。`receipts/build_*.json` に各生成条件を記録しました。
