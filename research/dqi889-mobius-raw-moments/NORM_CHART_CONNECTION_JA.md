# 最高スコア版DQIとノルム類位相回路の接続

親は総合スコア33.71001456を記録した候補ZIP内の `dqi.kmb` です。900量子ビット、552,060,948命令の非圧縮SHA-256 `091097cf3e3817009474ae3d5dbf742a3227e050d1deacef1a690989fa63fa6c` を照合しました。親の公開レジスタと5チャートの命令はそのまま使います。親を読み込む際に、5回現れるチャート内処理の各オペランドが同一であることを検査しました。KMBには各回の命令を直列化しています。 [チャートのオペランド境界](norm_chart_091097cf_layout.txt)

接続版は1,310量子ビット、645,621,262命令です。非圧縮SHA-256は `e9dfe40bccca30d10d2fde109245c13f99794b6f7d78b155feb2b5ed027277b0` です。保存したZstandardファイルを展開し、通し実測に使った命令とオペランドのSHA-256に一致することを確認しました。圧縮ファイルは448,361,782バイトで、SHA-256は `b3a92bf31576fdb268409b6cf1f5ab5cc7819c8dac7ad172b6b0b6cace0aa96a` です。

## 生70症候からの接続

公開ノルム類を1つ選びます。計測対象は指数が7 mod 63の65点です。公開マスク \(M\) を、その類の成分 \(M_C\) と残りの成分 \(M_{\overline C}\) に分けます。先に \(M_C\) を古典作業ビットに一時退避し、残りのマスクで5チャート本体を実行します。公開マスクを元に戻し、通常とは異なる順序に配置された親の70症候をSWAPで整列します。類内の位相計算後に、同じSWAP列を逆向きに適用します。最終位相は \(\langle M_{\overline C},e\rangle\oplus\langle M_C,e\rangle=\langle M,e\rangle\) です。各成分のマスクは任意です。

接続回路は生症候から可逆連分数で有理関数 \(N(z)/D(z)\) を計算します。

\[
\sum_{k=0}^{69} S_{k+1}z^k
\equiv \sum_i \frac{e_i x_i}{1+x_i z}
\equiv \frac{N(z)}{D(z)}\pmod {z^{70}}.
\]

各公開点 \(x\in C\) で \(D(x^{-1})=0\) を検査します。真のときだけ \(a_x=N(x^{-1})/D'(x^{-1})=e_x\) を使い、正確な重複度と8個の加重類内症候 \(q_j=\sum_{x\in C} a_xx^{j+1}\) を加算します。同時に類内マスクの内積を1補助ビットに計算します。重複度が4なら既存のGF(64)位相回路を物理的に呼び出します。4以外では内積ビットの位相を適用します。射影と連分数を逆順に実行して、70症候と追加量子作業線を復元します。事前に復号した入力、ビットプレーン多項式、入力依存の外部処理は使いません。 [可逆連分数の実KMBと再現コード](https://github.com/corcondor/gvqcc/releases/tag/dqi889-rank-completion-20261209) · [GF(64)の4点位相](NORM_CLASS_REDUCTION_JA.md)

## 有償命令の内訳

| 追加した回路区間 | 1ショットの有償命令数 |
|---|---:|
| 70症候の連分数変換と逆変換 | 6,012,024 |
| 65点の根・振幅・加重症候の射影と逆計算 | 74,230 |
| 4点以外の位相制御 | 18 |
| GF(64)の4点位相回路 | 7,568 |
| 合計 | 6,093,840 |

連分数変換が追加費用の98.7%を占めます。現在の配置では、親が位相計算に使う多項式と今回の位相回路の入力を共有していません。重複度が4以外のショットでも、重複度は量子データなので同じ有償命令を実行します。

## 通しKMBの実測

KickMix 1.0.0のNative実行で、各回路に同じ512入力と初期測定seedを与えました。親の平均は315,790.015625 paid、接続版は6,409,630.853515625 paidです。平均6,093,840.837890625 paid増えました。両回路で症候、補助量子線、公開マスクの復元誤りと位相誤りは各0件でした。接続版の追加古典作業線も512件すべて元に戻りました。

| 追加の通し検査 | ショット | 接続版の平均paid | 親の復元誤り | 接続版の復元誤り | 接続版の位相誤り |
|---|---:|---:|---:|---:|---:|
| 重み0〜35と任意の公開マスク | 256 | 6,330,735.781250 | 111 | 82 | 0 |
| 接続版SHAの既定salt先頭バッチ | 256 | 6,409,679.820313 | 0 | 0 | 0 |
| 接続版SHAの `notebook-verification` 先頭バッチ | 256 | 6,409,682.636719 | 0 | 0 | 0 |

位相誤りは復元に成功したショットで集計しています。重み0〜35の検査では、接続版の復元に失敗した82件のうち39件で生の位相ビットも不一致でした。この検査には対象類が4点の入力130件が含まれます。補助量子線、公開マスク、追加古典作業線の誤りは全1,280件で各0です。公式両saltの各102,400件検証は未実施です。 [通しKMBのNative原票](norm_chart_connection_native.json)

元の5チャート本体に同じ生症候と残余マスクだけを渡す診断で、症候を復元できなかった82件の位置が接続版とすべて一致しました。新しく接続したノルム類の区間に同じ256入力を直接与えた診断では、位相と復元の誤りは各0件でした。全体の費用削減と全重みでの完全復元は未達です。 [切り分けのNative原票](norm_chart_connection_diagnostic.json)

Lean 4.35.0で、マスク分割の位相、退避と復元、重複度4での排他的な位相選択、ノルム類の添字範囲を証明しました。 [Lean実行記録](norm_chart_lean.log)

## 再現

Windows x64、C++20、Python 3.12、KickMix 1.0.0を使用します。`GVQCC_889Q_000523bf_reproduction.zip` の `source` を展開します。`divisor_fraction.cpp` のSHA-256は `999b407d4723a7dfd0469921aa72ccd41ba59b4f6c37fe38b0f84bed801aa0d6` です。Native用の `folded_runtime.py`、`score_native256.py`、`native_gray.dll` は既存の5チャート・8チャート再現環境を使います。使用したDLLのSHA-256は `e5359a9435231800f2d61463619e0a148a592946b7caa73ab158648caf07fcbb` です。親ZIPには `091097cf` の `dqi.kmb` が必要です。

```powershell
$r = 'research/dqi889-mobius-raw-moments'
g++ -O3 -std=c++20 -iquote "$source" -iquote "$source/support" "$r/norm_chart_bridge.cpp" -o norm_chart_bridge.exe
g++ -O3 -std=c++20 -iquote "$source/support" "$r/norm_quartic_phase.cpp" -o norm_quartic_phase.exe
.\norm_chart_bridge.exe pieces 7
.\norm_quartic_phase.exe weighted-subfield 7 weighted-quartic.cols
python -B "$r/norm_chart_connect.py" --zip "$parentZip" --layout "$r/norm_chart_091097cf_layout.txt" --parts pieces --quartic weighted-quartic.cols --out connected.kmb.zst --receipt connected.json --folded "$folded" --runtime "$runtime" --engine "$engine" --klass 7 --salt-smoke
python -B "$r/norm_chart_connect.py" --zip "$parentZip" --layout "$r/norm_chart_091097cf_layout.txt" --parts pieces --quartic weighted-quartic.cols --receipt diagnostic.json --folded "$folded" --runtime "$runtime" --engine "$engine" --klass 7 --diagnostic
lean +leanprover/lean4:v4.35.0 -j 1 -DwarningAsError=true "$r/NormChartConnection.lean"
```
