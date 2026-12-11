# InvSqrt: 31Q タイル化 Tensor Train の全回路（研究用・不採用）

**31Qで合法全入力が位相許容範囲を通ったが、精密回転が多く、36Q基準の約156倍の費用になった。** 量子幅の削減と競技費用の削減は別。差し替え・採用・提出はしない。

| 大会配布検証器、各入力1ショット | 過去v2の36Q回路を再検証 | 今回のTT |
|---|---:|---:|
| 量子幅 | 36 | 31 |
| 命令数 | 34,832 | 101,930 |
| 平均 Toffoli-like | 1,432.246279 | 69,440 |
| 精密回転 / shot | 33 | 28,997 |
| 公式式の Toffoli-equivalent | 1,669.212729 | 302,882.180034 |
| 公式式の費用 Q×C | 60,091.658260 | 9,389,347.581039 |
| 最大誤差/許容値 | 0.9985689384 (x=716) | 0.3570360866 (x=511) |

[デフォルトsaltの原票](official_once.json)と[notebook-verification原票](official_notebook_once.json)は同一KMBで、合法入力3,133,452件を各1回網羅してPASS。[同条件のv2原票](baseline_once.json)はdefault salt。通常の各x 64ショットとKaggle提出は未実施。今回はHMR・R・測定乱数がないが、実行していないショット数は加算しない。実KMBを読み戻した[独立記号検証](symbolic_receipt.json)で全入力の位相と入力・補助線の復元を確認した。[Nativeパネル原票](build_receipt.json)は別途508種類（512ショット、パディング込み）。

## 方式

上位ビットで155個の2冪幅区間に分ける。区間左端L、下位ビットb_jに対し、s = Σ_j 2^j b_j / L とすると、逆平方根は L^(-1/2) × ∫_0^∞ t^(-1/2)e^(-t)e^(-st)dt / sqrt(π)。一般化Gauss–Laguerreの4項を採用し、各指数項を各ビットに分離した対角TT（**タイル内の結合次数は高々4**。全22ビットの大域TTがrank 4という主張ではない）。s ≤ 1/8 のため、4点求積の剰余は絶対値で L^(-1/2) s^8/4^4 以下。最終の位相精度判定には近似の見積もりだけでなく、実KMBの整数位相と公式整数参照値を使った。

TTを符号付き多重線形項に畳み込み、総絶対値が各タイルの誤差予算の0.42以下となる小項を除いた。上位ビット条件と下位ビット集合のANDを共有トライで構成し、Z_POWを作用させて逆順で全補助線を戻した。入力測定・入力依存のCPU処理なし。角度は2^-64 turnsの整数に変換し厳密な二進有理数としてKMXへ出力した。

[既存 #679](https://github.com/corcondor/gvqcc/pull/679)の量子線q35復元用Booleanデコーダー因数分解とは別。今回の31Qは関数全体の計算表現を置き換えたもの。[Kaggle公開37Qノート](https://www.kaggle.com/code/mizeroluckygall/quantum-circuits-33-210-shorter-chem-loaders)の公表幅は参照のみ。採点式は[主催論文 §III.1.3](https://arxiv.org/html/2610.23832v1)と[大会評価欄](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/overview)。[公開の別設計](https://github.com/blucca/quantum-circuit-research)も指数方向の展開で回転が増えると報告しているが、本実験とは別。既存比較用KMB・外部ノートは転載していない。

## 次の設計の判断基準

31Qで6.01万を切るにはC<1938.45。近似誤差ゼロと仮定しても、全域最小許容値と公式の合成価格から、**他の有料ゲートがゼロなら精密回転は273個まで**。平均Toffoliが1432.25なら、明示Tを無視しても74個まで。この制約は個々の精密回転への直接展開に対するもので、すべてのTT実装を否定するものではない。再検討するなら、各項に位相を付けず、タイルをまたいで共有する固定小数点出力に集約し、精密回転を出力桁のみに制限する。31〜34Q内での可逆な縮約・復元は未実装。

## 再現

[実KMBのzstd圧縮](invsqrt_qtt.kmb.zst)。圧縮SHA-256: fab32ce9e71c0405a27358bc995c90fb6b1f1945cf4d8d76c56403903755a156。非圧縮SHA-256: a44824fb48c98dde85717f5e20e22d11e732dbc60d430d7ee8f4e0754443f2b1。

生成環境 Python 3.12, numpy 2.3.5, scipy 1.17.0。使用native KickMixライブラリSHA-256: d965e0ad42e7e3a147d4b28d6971a517f772dd79795cfc364be2fe9ffe3a7b80（モジュール表示0.1）。大会配布verifier SHA-256: ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a。実行環境に大会配布verifierと互換native KickMixが必要。

```sh
zstd -dc invsqrt_qtt.kmb.zst > invsqrt_qtt.kmb
sha256sum invsqrt_qtt.kmb
python build.py --prefix 3 --rank 4 --prune .42
cmp invsqrt_qtt.kmb out/invsqrt_qtt.kmb
python verify_compiled.py invsqrt_qtt.kmb
python /your/official/invsqrt/verify_submission_invsqrt.py invsqrt_qtt.kmb --shots-per-x 1 --batch-size 588 --max-workers 4
python /your/official/invsqrt/verify_submission_invsqrt.py invsqrt_qtt.kmb --shots-per-x 1 --batch-size 588 --max-workers 4 --salt notebook-verification
```
