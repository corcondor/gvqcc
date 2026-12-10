# 生症候の線形位相を使ったノルム類マスクの接続

5チャート版 `091097cf` に、生70症候の線形位相を付与する回路を接続しました。ノルム類7の65点でマスクを零にし、その変更分の位相を親回路の前に付与します。親回路に生症候と変換後の公開マスクを入力し、終了後にマスクを元に戻します。前回の `e9dfe40b` で必要だった分子・分母の再生成、類内症候の生成、逆計算が消えました。 [前回の通しKMB](NORM_CHART_CONNECTION_JA.md)

新回路は900量子ビット、318,962古典ビット、562,326,472命令です。追加した1,561古典ビットは係数、二段変換の作業領域、位相に使う1ビットです。追加区間のCCX、CCZ、CSWAPは各0個です。非圧縮KMBのSHA-256は `097d1f4ea39498f086cb608abf6455127672cb0e04e7eae17104f9d5fe3f7bad`。圧縮KMBを読み戻し、Native実行に使った全命令列と同じSHA-256であることを確認しました。Zstandard圧縮ファイルは87,464,019バイトで、SHA-256は `527444308ebed5a380b4190f2faac51b784d3ff3f85e3b46b736361eebd0d7b0` です。

## 公式両saltでの判定

新回路のSHA-256から公式入力と測定seedを生成し、Native KickMix 1.0.0を使って固定済みの公式検証器を実行しました。各saltの原票400バッチと公式seed列を独立に照合しました。 [公式集計](norm_dual_official.json) · [既定saltの原票](norm_dual_default.jsonl) · [notebook-verificationの原票](norm_dual_notebook.jsonl)

| salt | 判定 | ショット | 復元誤り | 位相誤り | 公開マスク・追加古典線の誤り | 平均paid |
|---|---|---:|---:|---:|---:|---:|
| 既定 | PASS | 102,400 | 0 | 0 | 各0 | 315,833.397959 |
| `notebook-verification` | PASS | 102,400 | 0 | 0 | 各0 | 315,834.068125 |

前回の接続版と同じ通常512件では、平均6,409,630.853516から315,790.015625 paidへ減りました。315,072 paidの目標とストレスパネルでの完全復元は未達です。

## マスク差分を生症候から直接計算する式

12ビットのマスク \(M_x\) に対し、有限体トレースとの双対 \(m_x\) を \(\langle e_x,M_x\rangle=\operatorname{Tr}(e_xm_x)\) で定義します。\(x_{a,b}=2^a\omega^b\)、\(\omega=2^{63}\) とします。固定した類 \(a=7\) で、

\[
h_k=2^{-ak}\sum_{b=0}^{64}m_{x_{a,b}}\omega^{-bk},\qquad 1\leq k\leq65.
\]

\(p(X)=\sum_{k=1}^{65}h_kX^k\) は、対象類で \(p(x)=m_x\) を満たします。65は標数2で1になるため、逆変換の正規化係数は不要です。他の62類でも同じ \(p\) を評価し、マスクを \(m'_x=m_x+p(x)\) に変更します。

\[
\sum_x\operatorname{Tr}(e_xm_x)
= \sum_x\operatorname{Tr}(e_xm'_x)
  +\sum_{k=1}^{65}\operatorname{Tr}(h_kS_k),\quad
S_k=\sum_x e_xx^k.
\]

最後の項は古典ビットで制御したZで付与します。親の復号器が第一項を計算します。65点の変換では \(b=j_1+5j_2\)、\(k=k_2+13k_1\) を使い、指数 \(bk\) を \(j_1k+5j_2k_2\pmod{65}\) に分けます。固定係数の乗算とトレース変換は古典XORです。親の前後で同じマスク差分をXORし、最後に古典作業領域を消去します。

## Native比較

| 入力 | ショット | 親の平均paid | 接続版の平均paid | 接続版の復元誤り |
|---|---:|---:|---:|---:|
| 同一入力・同一測定seedの通常パネル | 512 | 315,790.015625 | 315,790.015625 | 0 |
| 重み0〜35のストレスパネル | 256 | 303,503.5234375 | 303,503.5234375 | 111 |

復元に成功したショットの位相誤りは各0件です。ストレスパネルの111件は元の本体と同じ入力位置でした。重み1〜17で症候復元に失敗し、重み18〜35の試行では失敗しませんでした。関連する公開源の復号器では抽出器のカットオフ18が記録されています。 [対応する既存の実装記録](../../dqi_gauge_expand_report.md) · [Native原票](norm_dual_native.json)

線形位相の区間は、独立に生成した重み1の256件でも検査しました。対象65点のマスクが全件で零になり、位相ビットはマスク差分から計算した値と全件一致しました。区間の往復後に症候、マスク、補助古典ビットが全件復元され、paidは0でした。Lean 4.35.0で、二進位相の分割、マスクの復元、65点変換の指数分解など6命題をコンパイルしました。有限体全体と親回路の形式同値はこのLean検査の範囲外です。 [区間のNative原票](norm_dual_boundary_receipt.json) · [Lean原票](norm_dual_lean.log)

## 再現

親ZIPの `dqi.kmb` の非圧縮SHA-256は `091097cf3e3817009474ae3d5dbf742a3227e050d1deacef1a690989fa63fa6c` です。Windows x64、C++20、Python 3.12、KickMix 1.0.0、既存の `native_gray.dll` と `folded_runtime.py` を使います。 `$runtime` は固定済みの公式評価器と `score_native256.py` があるディレクトリです。

```powershell
$r = 'research/dqi889-mobius-raw-moments'
$inc = 'research/889q-short-rank35-20261209/two-anchor-completion/general/completion/support'
g++ -O3 -std=c++20 -iquote $inc "$r/norm_dual_boundary.cpp" -o norm_dual_boundary.exe
.\norm_dual_boundary.exe physical 7 "$r/norm_dual_syndrome_wires.txt"
$options = @('--zip', $parentZip, '--parts', 'physical', '--kmb', 'norm-dual.kmb.zst',
             '--layout', "$r/norm_chart_091097cf_layout.txt", '--folded', $folded,
             '--runtime', $runtime, '--engine', $engine, '--receipts', 'replay',
             '--klass', '7', '--workers', '8')
python -B "$r/norm_dual_trial.py" @options --materialize-only
python -B "$r/norm_dual_trial.py" @options --official
python -B "$r/norm_dual_boundary_check.py" --parts physical --wires "$r/norm_dual_syndrome_wires.txt" --folded $folded --runtime $runtime --engine $engine --receipt boundary.json --klass 7
lean +leanprover/lean4:v4.35.0 -j 1 -DwarningAsError=true "$r/NormDualMask.lean"
```
