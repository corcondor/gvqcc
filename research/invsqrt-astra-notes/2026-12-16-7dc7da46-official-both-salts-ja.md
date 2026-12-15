# InvSqrt36 7dc7da46：D11 完成回路の公式検証器による両 salt 検査

**default・notebook とも PASS。** 全 3,133,452 入力×各64ショット、計 401,081,856 ショット。36Q・一般角33・期待 T=6。**期待実行 paid は 1,393.6875 → 1,393.1875、期待費用は 58,717.018456 → 58,699.018456。** 目標の 1,390 未満にはさらに 3.1875 を超える純減が必要。これは公開検証器のローカル結果であり、Kaggle には提出していない。

[親の公式検証集計](https://github.com/corcondor/gvqcc/blob/8f9198a0e9f03780a2f52b38c6ed58e7780b7acb/research/invsqrt-astra-notes/astra-50659ac5/VERIFIER_SUMMARY.json) と同じ標準問題。親子では KMB の SHA が異なるので、同一 salt でも乱数列は異なる。理論差と実測差を分ける。

|salt|親 paid → 子 paid|親費用 → 子費用|実測差 paid / 費用|
|---|---|---|---|
|default|1,393.6872410404 → 1,393.1878575529|58,717.00751744 → 58,699.03311710|−0.49938349 / −17.97440034|
|notebook|1,393.6879867236 → 1,393.1874949487|58,717.03789568 → 58,699.01871941|−0.50049177 / −18.01917628|

## 何が効いたか

[前報 D10–D11](2026-12-16-1393-1875-d11-scale-quotient-ja.md) の親 KMX L9112–9373。小入力の識別子 χ を固定したまま、HMR の対象 E を作る2因子を共同変更した。4倍入力による差分商を利用し、b474(E+χ) を後段の 525 箇所の Z・CZ に配分した。これにより親 L15808 の `CCZ q18 q22 q0 if b474` が消えた。[Khattar ほか §II.1 式(1)](https://arxiv.org/html/2610.23832v2) による HMR の符号 (−1)^(m f) が不変量。χ だけ合えばよいのではなく、E の変化による符号も全経路で消す必要がある。未加工コイン b474 が1の確率は1/2なので、期待差は正確に 0.5 paid。角度と T に期待増分がなく、幅36なので費用差は18。

- SHA-256 親 `50659ac594bfea6b4bdc80ddba14ba71c2f7f462735e4a876d1d82b9fc8848d8` → 子 `7dc7da4634dc19525777b2b014a7b76e69338b47ba0be4632abec9d9118bf54e`。
- 子 33,539 命令、静的 paid 1,484、反応深さ 1,295。命令列そのものは親より長い。
- 両 salt とも最大誤差比 0.9985689384124458（x=716）、回転誤差予算 3.034714522048628×10⁻¹³。実行 T は default 6.000198782365263、notebook 6.000049456238679。
- 入力・作業線復元、位相許容範囲に不合格なし。これは基準関数との位相誤差が数学的に0という意味ではない。別途、全入力・全形式 HMR に対する親子間の出力と相対位相差は0、独立パネル65,536ショットでも差異0。

## 検証と再開の記録

公開検証器 `verify_submission_invsqrt.py` の SHA-256 は `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`。[並列実行と再開用の driver](https://github.com/corcondor/gvqcc/blob/8f9198a0e9f03780a2f52b38c6ed58e7780b7acb/research/invsqrt-astra-notes/astra-50659ac5/certify.py) は分配処理だけを替える。検査・乱数・採点式は元の verify を呼ぶ。実行ソース SHA-256 `e33ade6e8ce0de28c8828544fb98dacd9b26e735fd5b7aedc23ebaeb18557c0e` は Git 版の末尾空白だけを取り除いて CRLF を2つ足したもの。検査条件：n_p=10、β=1、精度24、全域、batch=5,376。seed の明示上書きなし、SHA＋各 salt を使用。

```sh
python strict_d11_recipe.py child828.kmb strict_d11.kmb
python -u strict_d11_check.py
python -u certify.py strict_d11.kmb "$VERIFIER" --workers 3 --shots 64 --batch 5376 --salts default
nice -n 15 python -Bu d11_certify.py strict_d11.kmb "$VERIFIER" --workers 3 --shots 64 --batch 5376 --salts notebook
```

この4行は親からの最短の再生手順。検査済みの salt は再実行不要。研究環境での KMB・再生成ファイルや生ログは本ノートに添付していない。

1. Windows（Python 3.12.10、NumPy 2.5.5、KickMix 1.0.0）：PID 21032 は当初 `--salts default notebook` で起動。default 583/583、200,540,928 ショット、計測された分配部分 1,806.05秒。notebook 実行途中に接続が切れた。中断した分を加算せず、default の結果は上書きしなかった。
2. Linux（Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0）：別環境で e7a53210 から再生成し、親と子の SHA がどちらも一致。記号検査を再生（2.215秒、CPU 2.209秒、PID 43）。以前の検査プロセスが終了済みであることを確認し、notebook のみ最初から実行。PID 15（環境内）、583/583、200,540,928 ショット、計測された分配部分 374.81秒。各 salt の総 CPU 時間は未計測。
3. notebook は応答レコードの 583 個の区間と seed を再構成し、過不足・重複なしを再検査。合計 paid=279,391,113,115、T=1,203,255,486、一般角=6,617,850,624。最小余裕 58,803,291 tick（1 tick は 2⁻⁶⁴ 回転）。ε=π×最小余裕/2⁶⁴/33 と公式の rotation_t_count を用いた費用再計算まで一致。検証集計ファイル SHA-256 `652abcadcb6dd9cb206af43ebeb2453c3cffd3501f2bfd08ef428945b45b840a`。

並列検査を完了したので両 salt とも停止。次の研究の基準は 7dc7da46 とする。新しい回路にはこの salt 結果を流用しない。
