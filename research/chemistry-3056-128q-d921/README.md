# Chemistry ANGLE D921: 3,056 paid / 128Q

公式検証器の費用は両 salt とも **237,901,775.35106415**。D914比で **2 paid、75,922.06** 削減。Kaggleには未提出です。

- [採用回路 ZIP](Chemistry_3056_128Q.zip)：実 KMB 15本と提出用 NPZ。
- [研究ノート](research-note-ja.md)：長方形差分を保つ座標変更、Bank 0 のタグ再計算削減、条件付き下界。
- [Bank 0 合成コード](release2/emit.py)、[合成入力](release2/batch85.json)、[探索コード](release2/search.py)、[全履歴検証コード](flex/exact128.py)。
- 検証原票：[全履歴](results/best_exact.json)・[default](results/best_default.json)・[notebook-verification](results/best_notebook.json)。

## 検算

`python3 verify_receipts.py` は、ZIPの実データと保存済み原票3件の識別子を照合します。公式検証器の再実行ではありません。

Bank 0 の合成と全履歴検査には、競技配布の KickMix と NumPy が必要です。

```bash
python3 -m zipfile -e Chemistry_3056_128Q.zip accepted128
export ANGLE_PARENT="$PWD/accepted128"
export PYTHONPATH="$PWD/d914/base/solver"
mkdir -p derived
python3 release2/emit.py release2/batch85.json derived/bank0-raw.kmb
python3 flex/release.py derived/bank0-raw.kmb derived/angle_k_0.kmb
cmp derived/angle_k_0.kmb accepted128/angle_k_0.kmb
python3 flex/exact128.py accepted128
```

この公開版には、採用版の回路・合成コード・証明データ・検査原票を収録しています。全バンクを親版から再構築する当時の `rebuild.sh` も残していますが、その実行には別途、当時のD914研究資料と作業入力が必要です。探索コードは作業時の相対パスを維持しています。

3,056 paid の下界は論文で指定した制御・関数空間の範囲内です。任意の128Q回路に対する最適性は証明していません。
