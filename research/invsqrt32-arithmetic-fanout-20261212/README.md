# 逆平方根の位相判定を算術の途中に挿入する

原回路の制作者は Syed Asad Ali。改変の系譜は [NOTICE](NOTICE) と [統合元の記録](integrated/NOTICE)、再利用条件は [LICENSE.txt](LICENSE.txt) に記載した。2026年12月12日の研究記録。Kaggle未提出。

**32回転の最良値は [統合版の回路](integrated/invsqrt.kmb) の 62,907.36。競技費用では [既存の33回転版](integrated/reference33.kmb) の 60,073.74 が優位。** 以下は全て36量子ビット。費用は低いほどよい。paid は実行された CCX、CSWAP、CCZ の合計。表では一般角合成前の期待値を示し、費用欄には検証器の実測平均を使った。

| 回路 | 精密回転 | 期待paid | 期待T | 空saltの費用 | notebookの費用 |
|---|---:|---:|---:|---:|---:|
| 親 f5d4cad3 | 33 | 1,432.75 | 4.5 | [60,109.7920](receipts/parent_default.json) | [60,109.7651](receipts/parent_notebook.json) |
| 既存 8f175a39 | 33 | 1,431.50 | 5.5 | [60,073.7445](integrated/default64.json) | [60,073.7258](integrated/notebook64.json) |
| 前回 fb202010 | 32 | 1,505.25 | 4.5 | [63,338.8969](receipts/previous_default.json) | [63,338.9340](receipts/previous_notebook.json) |
| [今回の共有版 d8924d40](invsqrt.kmb) | 32 | 1,495.00 | 4.5 | [62,943.3250](verification/default.json) | [62,943.3133](verification/notebook.json) |
| [今回の統合版 f41ff766](integrated/invsqrt.kmb) | 32 | 1,493.75 | 5.5 | [62,907.3592](integrated/verification/default.json) | [62,907.3465](integrated/verification/notebook.json) |

各欄は全3,133,452入力を各64ショット、1 saltあたり200,540,928ショットのPASS。今回の2行は公開検証器をローカルで実行した。上3行は先行原票を再掲した。8f175a39 は作業資料 InvSqrt36Q_60073_20261212.zip の回路で、今回も親から同一のバイト列を再生成した。前回の成果は [9602554b](https://github.com/corcondor/gvqcc/tree/9602554bbbfc0c03739ee47a41e12aa515700c9f/research/invsqrt32-temporal-guard-20261212)。共有版と統合版の最悪誤差比は 0.9999704176061638（x = 484）、最小余裕は 1,478,462 × 2⁻⁶⁴ 周（x = 791,035）。後者から合成精度が決まる。

## 費用の内訳

1. 反転が必要な74入力の分割を変更し、アフィン条件を43本から40本に減らした。4組共通の一致条件 E を外に出すと、残りは8、8、9、11本となる。最初に空いている累積線と、測定後に条件付きで再計算する分割を利用した。親からの追加期待費用は72.50から62.25 paidへ減り、幅を掛けると369の低減。
2. 32角を再調整して最小余裕を1,318,992から1,478,462単位へ増やした。回転合成の費用がさらに約26.6下がった。
3. 33回転版の [小入力の選別と位相判定の2区間](integrated/METHOD_JA.md) を共有版にも適用した。[選別](integrated/selector.json) と [位相](integrated/phases.json) の局所等価性を別々に検算した。期待paidはさらに1.25減り、Tは1増えるため差引き36下がる。実測差には分岐の標本変動を含む。

したがって空saltで前回より431.54（0.6813%）低い。33回転版との差は2,833.61。期待paidの差62.25に加え、厳しい合成精度のため合成費用が約16.46 Toffoli相当高い。現在の余裕のまま補正部分を全て無料にしても逆転できない。

## 共有した積は何に効いたか

[数式と探索範囲](MATH_JA.md) で条件を導く。元の算術の5個の積を4個と1個に分ける。最初の判定の値を変えない方向に限り、最後の積を判定後へ動かせる。積の出力先を判定線に変更し、前後のCXで算術の4本も更新した。追加レジスタは不要。条件付きCZで測定後の符号を補正する。

| 方式 | 追加期待paid | 命令数 | 空salt全入力各1回 |
|---|---:|---:|---:|
| 追加の積を位相に使わない | [62.25](receipts/folded_audit.json) | 36,447 | [62,943.49](receipts/folded.json) |
| 同じ積を位相用に別途計算 | [63.25](receipts/separate_audit.json) | 36,455 | [62,979.06](receipts/separate.json) |
| 算術用の積を位相と共有 | [62.25](audit.json) | 36,464 | [62,943.29](receipts/one.json) |

後ろの2行は位相制御の全入力ビット列が一致する。共有により1 paidを節約した。先頭との比較では全域の最小余裕と期待費用は同じ。共有で得られる自由度を使い、該当125,085入力の最小余裕を約60.19倍にした。一方、全域の正規化誤差の二乗平均は0.076076から0.076306へ少し増えた。[整数単位の全探索](receipts/scan.json) に不合格の候補も残した。費用低減の主因は分割、測定後の再計算、角度の再調整、先行2区間の統合にある。

## 再現方法

Python 3.12、KickMix 1.0.0、NumPy 2.3.5、SciPy 1.17.0、g++ と libstdc++ で再現した。このディレクトリで実行する。最初の検査にはPython標準ライブラリだけを使う。

```bash
python checks.py
python -m pip install -r requirements.txt
bash reproduce.sh --search
```

[再現スクリプト](reproduce.sh) は一時ディレクトリ内で親を復元し、実回路、比較候補、全入力の整数位相、局所分岐、下界を検査する。--search を付けると初期74点から採用した112番目の完全分割とLPも再計算する。環境により同点解や乱数による並べ替えが変わりうる。採用した [判定と角度](plan.json) からの生成はこの再探索を必要としない。

[公開検証器](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py) の絶対パスを指定して再測定できる。スクリプトがSHA-256を検査し、各ディレクトリの verification を更新する。今回の両実行ともバッチ幅は2,044、各saltに4ワーカーを割り当てた。

```bash
export VERIFY=/absolute/path/to/verify_submission_invsqrt.py
bash full.sh
(cd integrated && bash full.sh)
```

37Qの比較用回路は [extra.py](extra.py) で再生成する。全入力各1回のみ。費用が高いため不採用。
