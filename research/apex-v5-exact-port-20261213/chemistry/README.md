# Apexの係数更新を3185-paid ANGLEへ移植

親は受理済みKaggle提出 #59633099 の `submission_3185_verified.zip` から取り出した Chemistry。ANGLE 15本と解読後の角度語、Givens木を固定し、`W` と `H2_I` を同時に更新した。親と候補のSHA-256は [pins.json](pins.json) に記録した。

| 指標 | 親 | 候補 |
| --- | ---: | ---: |
| Chemistry費用 | 242,778,329.13144565 | 242,778,329.12511757 |
| λeff | 46.86152787070732 | 46.86152786948586 |
| 一体残差 (Ha) | 0.01999999997999671 | 0.019999999995000052 |
| 二体残差 (Ha) | 0.019999999977151146 | 0.019999999994999722 |
| E_gap (Ha) | 3.914898000050016 | 3.914898000009998 |
| ANGLE paid／片道 | 3,185 | 3,185 |
| 総Toffoli／量子幅 | 12,792／405Q | 12,792／405Q |

公式検証器で候補はデフォルトと `notebook-verification` の両saltで各78,016ショットPASS。両原票の全フィールドが一致した。

他部門を固定した33.77725点に対して改善は約 `2.93e-10` 点。表示スコアは変わらず、境界余裕も小さいため研究結果として保存する。

## 係数更新

[Apex V5](https://www.kaggle.com/code/kalidenaiarys/vqcc-33-63239-lb-apex-dqi-chemistry-refit?scriptVersionId=381783078) の固定角度・割当て制約つき最適化を親の係数に合わせて実装した。対称行列の下三角をFrobenius内積保存の座標に写し、各ブロックのGram差分から二体残差と勾配を計算する。二体係数と恒等オフセットの勾配を共通空間に置き、固有値の絶対値の折れ点、左右の残差、SOSギャップの制約に接する方向を求めた。各更新後にHungarian割当てと厳密なGram残差を再計算し、3更新が通った。V5の重み更新・オフセット更新・低次元更新をそのまま親に適用した比較では、受理された更新はゼロだった。

## 再現

親ZIPから `dfthcsos/` を展開する。公式データと公式DFTHC検証器を用いる。検証器 `verify.py` のSHA-256は `0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d`、FCIDUMPのSHA-256は `e5a48af746fd075026dec9e8f5df2d363802a121e8c53af9a0b984bde695e1bd`。

```sh
python replay.py parent/dfthcsos candidate
PYTHONPATH="$official_verifiers:$kickmix_path" OPENBLAS_NUM_THREADS=2 python -m dfthcsos.verify candidate
PYTHONPATH="$official_verifiers:$kickmix_path" OPENBLAS_NUM_THREADS=2 python -m dfthcsos.verify candidate --salt notebook-verification
```

`replay.py` は親16ファイルを照合し、記録したXOR差分を適用する。NumPy 2.3.5では候補NPZのSHA-256まで一致した。探索を再実行する場合は、同じ `PYTHONPATH` と NumPy 2.3.5、SciPy 1.17.0、OpenBLAS 2スレッドで `python refit.py parent/dfthcsos/submission.npz refit.npz --rounds 5`。固有分解や浮動小数演算を行うため、探索の出力は環境で変わりうる。

方法の出典は Kaliden Aiarys の Apex V5（Apache-2.0）と、同ノートブックの継承元である Ertuğrul Özer、Syed Asad Ali、Pranav Siyan らの公開研究。ANGLEバイナリは親から再現時に取り出す。
