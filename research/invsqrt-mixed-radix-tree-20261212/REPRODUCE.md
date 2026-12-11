# 再現と検証

このディレクトリで実行する。動作確認環境は x86-64 Linux、Python 3.12.16、g++ 14.2、NumPy 2.3.5、Kickmix 1.0.0。Python のアサーションを有効にしておく。配布物の整合性確認は Python の標準ライブラリだけで動作する。

## 最良回路の確認

```bash
sha256sum -c SHA256SUMS
python check_delivery.py
python -m pip install -r requirements.txt
bash reproduce.sh
```

[再生成](reproduce.sh)は、切片・一次・二次係数の探索、補正前の実回路、切片を変更できる範囲の算出、決定木の生成、三進の読み出し順の探索、簡約、全入力での位相・消去・復元検査を行う。作業ファイルは cache/ に置く。係数表、補正計画、回路、独立検査の記録を配布物と照合する。乱数を使う決定木コンパイルの探索順は固定した。

## 公開公式検証器での再実行

[固定したソース](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py)のファイルを取得する。実行前にスクリプトがSHA-256を確認する。再実行により verification/default.json と verification/notebook.json は更新される。

```bash
export VERIFY="$(pwd)/verify_submission_invsqrt.py"
curl -fL https://raw.githubusercontent.com/Inzainos/quantum-circuit-compilation/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py -o "$VERIFY"
bash full.sh
python check_delivery.py
```

バッチは2,044件、両条件とも入力ごとに64ショット、手動の seed 指定はなし。並列数は条件ごとに既定4で、環境変数 WORKERS で調整できる。1回の通し検査は3,133,452入力。合格した回路の費用は小さいほど良い。

## 比較実験

[全回路の表](results/circuits.csv)の trial 列を指定できる。Python の引数には拡張子を付けない。次の例では、周期的な桁順で違反のあった2区間だけを補正した回路を再生成し、ハッシュを確認する。先に reproduce.sh で fit をコンパイルしておく。

```bash
python replay_trial.py per_0
python "$VERIFY" cache/rebuilt_per_0_tree.kmb --shots-per-x 1 --batch-size 2044 --max-workers 2 --salt ""
```

全系列の探索を再実行する場合は次を使う。results/ 内の探索結果を更新するので、配布時の状態を残すには別コピーで実行する。

```bash
JOBS=4 bash run_search.sh
bash run_plans.sh
python challenger.py
```

- [orders_exact.csv](results/orders_exact.csv) は冒頭220行が二進3桁・三進9桁の全配置。末尾3行は三進だけ、二進6桁、二進9桁の比較用。 [orders67_exact.csv](results/orders67_exact.csv) は二進6桁・三進7桁の全1,716配置。 [cuts_exact.csv](results/cuts_exact.csv) は初期値、探索窓、桁別の省略量の比較で、最初の40行は10例×4条件。 [quadratic.csv](results/quadratic.csv) は二次項の省略設定360例の保守的な判定だけを含む。4表の設定を重複除去すると2,511条件。
- rad または radices は下位桁からの基数列。sk または skip はその順に積の下位ビットをいくつ省くかを A=0、B=1、…、L=11 と符号化したもの。edge は二次項の高い入力位置での追加の打ち切り、drop は低い位置での係数ビット別の打ち切りマスク。[fit.cpp](fit.cpp) と [narrow.py](narrow.py) で同じ設定を使う。
- mode 0 は区間の相対誤差の保守的な上界を最小化する。1 は偶奇ごとの余裕の下界を最大化する。2 は1で二次テイラー初期値、3 は1で四次補正を外した初期値、4 は1で一次・二次係数の近傍探索を行わない。いずれも切片は探索する。
- bad_charts は保守的な判定を外れた区間数。violations は [exact.cpp](exact.cpp) で目標と許容誤差を整数比較した違反入力数。min_margin_units の単位は 2⁻⁶⁴ 周。負なら超過。上位の桁の省略数が0なら寄与の総和が桁順に依存しないため、同じ省略式では係数探索を共有する。算術モデルは回路配線、測定、復元の検証を含まない。
- *_plans.json は切片の分岐案。reserve は最小余裕の目標（10⁻¹² 周）。内部の margin_ps も同じ位相の単位。estimated_raw_cost は読み出し費用を補正前の値に固定した見積もりで、最終順位には使わない。 [order_6_schedule.json](results/order_6_schedule.json) の遷移行列は一次係数と末尾の三進桁を固定したもの。目標5.4でも同じ行列と最適順になることを再生成で照合する。
- [circuits.csv](results/circuits.csv) は32本のKMBをそれぞれ公式検証器で確認した結果。30本が全入力各1回を通過し、2本は違反を検出した時点で終了した。raw 設定、分岐数、簡約、読み出し順の変更の有無とSHA-256を保持する。dp54 が配布した実回路。試行名 best は探索中の略称で、順位は score 列を参照する。 [receipts_map.py](receipts_map.py) は実験時の全作業用回路からこの表を集計するためのコード。各回路は [replay_trial.py](replay_trial.py) で個別に復元できる。
- [図の再作成](plot.py) には Matplotlib 3.10.8 と Noto Sans CJK JP を使用した。

全入力の算術判定、公式の1ショット比較、最良回路の両条件64ショットはそれぞれ異なる検証段階。全候補の厳密最適性や、任意の入力範囲での正しさを主張しない。
