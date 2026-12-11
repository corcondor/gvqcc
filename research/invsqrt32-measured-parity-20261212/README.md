# 36量子ビット・32回転で逆平方根の位相を補正する

[実回路](invsqrt.kmb) は全入力各64ショットを2通りの乱数条件で通過した。既存の32回転版から費用を **7.49%削減** できた。33回転の親回路のほうが安いため、提出候補は入れ替えない。Kaggle未提出。

原回路の作者は Syed Asad Ali。継承した変更と出典は [NOTICE](NOTICE) と [Apache-2.0](LICENSE.txt) に記載した。今回の変更は角度の再調整、4組のパリティ判定、測定の移動、測定結果による符号補正。

## 公開検証器での比較

入力 x は1から3,133,452まで。各欄200,540,928ショット。費用は小さいほど良い。検証器の既定のseed導出を使用したので、同じsaltでも回路が変わると乱数列が変わる。

| 36量子ビットの回路 | 回転 | 空salt | notebook |
|---|---:|---:|---:|
| 親 f5d4cad3 | 33 | [60,109.7920](verification/parent_default.json) | [60,109.7651](verification/parent_notebook.json) |
| 先行の5組版 | 32 | [69,129.4631](receipts/fused_64_default.json) | [69,129.4661](receipts/fused_64_notebook.json) |
| 今回の4組版 | 32 | [63,950.9588](verification/default.json) | [63,950.7823](verification/notebook.json) |

先行の64ショットの原票は [corcondor/gvqcc の既存実験](https://github.com/corcondor/gvqcc/tree/3c874a299446a3bed79d7338679f75be9adc8717/research/invsqrt-streamed-phase-20261212/narrow/selector) から引用した。親と新しい32回転版は今回検証した。別の33回転候補 b0be5e29 にも [各1回で60,091.89の記録](https://github.com/corcondor/gvqcc/blob/3b821cc2a49700cc184f9b9474a09d55a1906500/research/invsqrt-full-shared-20261212/receipts/check_baseline_default_one.json) がある。本実験は変更点を分離するため親を f5d4cad3 に固定した。

![全入力を各1回で比較した費用と、補正が必須の入力の分布](progress.svg)

## 仮説と結果

- **失敗する入力は少数の区間にまとまるか。** 単純に1角を削ると1,097件が許容外。今回の角度に調整すると74件になった。入力順に並べると、隣り合う違反入力の間には必ず反転禁止の入力がある。この角度のまま数直線上の区間で補正するには最低74区間必要。[入力別の余裕](runs/required.csv) は1単位が 2⁻⁶⁴ 周。
- **判定に使う情報を変えるとまとまるか。** [生の各線を読む貪欲決定木](runs/trees.json) は3通りで補正側の葉が58〜60個。複数線の偶奇をまとめて調べる方法では、4組の条件で全件を救済できた。3組の貪欲探索は300回で最大56件。3組一般の不可能性は示していない。葉の数とゲート数は別の指標。
- **補正が他の入力を壊さないか。** 実際に反転したのは6,092件。そのうち6,018件はどちらの判定でも許容内。最小余裕は 7.15027 × 10⁻¹⁴ 周で x = 12,998、最大誤差比は0.9999679004で x = 716。[全入力の位相検算](runs/exact.json) は測定がすべて0の履歴。[追加回路の全測定分岐の照合](runs/audit.json) は全入力で符号、制御、復元の不一致が0件。
- **競技費用を下げられるか。** 先行32回転版に対して追加のToffoli換算費用は226個から期待値89.5個へ減った。親との比較では合成精度の負担も約17.2個増えた。次は元の演算を共有しつつ、最小余裕も同時に広げる必要がある。

[手法、限界、費用の式](METHODS.md) ・ [7回路の比較](costs.csv) ・ [180試行の集計](margin_scan.csv) ・ [余裕を増やした場合](high_margin.csv) ・ [4組にした52案](covers.csv) ・ [固定条件の整数証明](proof/README.md) ・ [3線の判定条件の証明](select/README.md)

## 再現方法

Python 3.12.16、Kickmix 1.0.0、NumPy 2.3.5、SciPy 1.17.0、g++ 14.2.0、Linux x86-64。最初の検算はPython標準ライブラリだけで動く。親回路の復元と候補7個のハッシュ確認は同梱資料だけで実行できる。

```bash
python checks.py
python -m pip install -r requirements.txt
bash reproduce.sh
python summary.py
bash search.sh
```

再探索の時間を短縮するため、既定では採用案の初期角度から4組を再発見する。全体を試す場合は `bash search.sh --all`。その場合も新しい作業ディレクトリを作る。数値ライブラリやシャッフルの実装によって同点の解が変わることがある。保存済みの角度からバイト単位で回路を生成する手順は再探索に依存しない。探索中の大きな中間配列は同梱していない。

[公開検証器](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py) を指定して次のコマンドで最終回路を再検証できる。検証器のハッシュを実行前に確認する。結果は verification 内の default.json と notebook.json を更新する。

```bash
VERIFY=/path/to/verify_submission_invsqrt.py WORKERS=4 bash full.sh
```

## 参照した実装と論文

- [Qualtran の And と MultiAnd](https://github.com/quantumlib/Qualtran/blob/main/qualtran/bloqs/mcmt/and_bloq.py) の測定と古典条件付き CZ を確認した。参照時のファイルの Git blob は 9ba70d2e7248347893e819ca7eb81c73c7b0514e。
- [Gidney, Halving the cost of quantum addition](https://arxiv.org/abs/1709.06648) の一時的な論理積と測定による消去を利用した。
- [Khattar & Gidney, Rise of conditionally clean ancillae for efficient quantum circuit constructions](https://arxiv.org/abs/2407.17966) の条件付きで初期値が分かる作業線を用いた。
- [Meuli et al., The Role of Multiplicative Complexity in Compiling Low T-count Oracle Circuits](https://arxiv.org/abs/1908.01609) の XOR と AND を分けた論理回路の評価を参考にした。表の数値は競技検証器の費用式で測った。
