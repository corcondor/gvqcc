# 追加資料と実装上の使い分け

調査日 2026年12月20日。以下は読んだ範囲と、今回の実装に対応する箇所である。論文の頁数は取得した arXiv PDF の頁数。本文抽出結果の行を照合し、今回必要な定義、仮定、式、実験記述を重点的に読んだ。図版・全引用やリポジトリの全ファイルを精読したという主張はしない。

| 資料 | 照合した点 | 今回の処理 |
|---|---|---|
| [Mazumder, Exact T-counts of CCZ layers from an isotropy bound](https://arxiv.org/abs/2610.01024) 35頁 | 等方性による独立層の下界、Appendix C の splice と重複消去 | 独立な m 組の CCZ で 6m+1、共通制御が1つの扇形で 4m+3。前者の条件から外れる段間の一次関係を実データで検出。一般定理の新規性は主張しない |
| [Amy, Lunderville, Linear and non-linear relational analyses for Quantum Program Optimization](https://arxiv.org/abs/2410.23493) 34頁 | 代数関係を使った別時刻の位相制御の同定 | 入力からの評価写像を使い、後の線が張る空間に入る間だけ位相項を保留 |
| [Ruiz et al., Quantum Circuit Optimization with AlphaTensor](https://arxiv.org/abs/2402.14396) 44頁 | 対称テンソルの分解と実装のコスト | テンソルの列に測定時刻と寿命を付け、保存できなければTを支払う。学習モデルの訓練は行っていない |
| [Heyfron, Campbell, An Efficient Quantum Compiler that Reduces T Count](https://arxiv.org/abs/1712.01557) 19頁 | 低次数のモーメントとパリティ項の圧縮 | 奇数項だけの判定を超えて、実命令の符号付き係数を mod 8 で検査 |
| [Amy, Azimzadeh, Mosca, On the CNOT-complexity of CNOT-phase circuits](https://arxiv.org/abs/1712.01859) 21頁 | パリティ回路、Gray符号を利用した巡回 | 逆平方根は q7 を8回のCXで戻す。化学は制御2本を対で持ち越す |
| [Patel, Markov, Hayes, Efficient Synthesis of Linear Reversible Circuits](https://arxiv.org/abs/quant-ph/0302002) 12頁 | 有限体上の可逆線形変換のCNOT合成 | 化学の5バンクで GL(4,2) 内の遷移を列挙し、対応する積の書き込みを維持 |

### 先行コード

[isotropy-floor-code](https://github.com/arulrhikm/isotropy-floor-code) の claims.py から scripts/splice_engine.py（blob fa1f0c99c03fc2f0e85cf9bc3e09d9fbafe0425e）と scripts/overlap_layers.py（d7b95ff8a3333c6bc047a755dc483e22a6054e55）を照合した。前者は集合の対称差で奇数項の一致を扱う。後者は共有変数を持つブロックの具体構成とモーメントを検査する。Braid26 は独立実装で、物理線の時刻別の可読性と古典ガードの確定を追加条件にした。これらの論文付属コードの転載は含まない。

### corcondor/gvqcc との照合

前回の690 PRの索引を基に、GitHubで番号順と最新PRを再確認した。確認範囲で最新番号は693。今度は次の5ファイルを各PRのheadから取り直した。パスと固定SHAは github.tsv にある。

* [#1](https://github.com/corcondor/gvqcc/pull/1) の化学射影検査で、直交射影による必要条件と実装の可否の区別を確認。今回も階数変化だけで費用を計上しない。
* [#132](https://github.com/corcondor/gvqcc/pull/132) の v55_radix4_core.py は精度を固定小数点整数で照合する。今回の回転余裕の上界は角度の符号と丸めの差まで含む。
* [#690](https://github.com/corcondor/gvqcc/pull/690) の replay.py は固定したANGLE集合に係数変更を適用する。今回は係数ファイルのSHAを固定し、ANGLEの命令を書き直した。
* [#691](https://github.com/corcondor/gvqcc/pull/691) の atg_care7_care8.py と solve_H7_and_pebbled_H6.py では到達集合上の次数と補助線つきの積を調べている。今回は、実数上の精度条件から強制される行と、ある時刻の二次式が作れる列を結びつけた。

動的計画、実KMBの命令対照、化学の経路検算は本パッケージ独自の比較資料である。ベンチマークのライセンスと原回路の帰属は同梱の NOTICE および LICENSE.txt に従う。
