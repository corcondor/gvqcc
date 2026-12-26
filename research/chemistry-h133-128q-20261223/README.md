# Chemistry ANGLE 3,078.875 paid・128Q

[検証済み ZIP](Chemistry_3078_875_128Q.zip) に実 KMB 15本と submission.npz を収録した。1パスの期待値は **24,631/8 paid**。測定結果に応じて3,078または3,079になり、**どの履歴でも3,079以下**。公式評価器の2回の費用のうち高い方は **238,770,138.10**。Kaggle への提出はしていない。

## PR #700 の再検証と今回の差分

[PR #700 の対象コミット](https://github.com/corcondor/gvqcc/tree/2c1b96cf84489b08c7204f9c022720b20d4ecb79/research/chemistry-3083p125-bank0-227p125-128q-20261223) の ZIP と16ファイルのハッシュを確認し、Bank 0 の係数から作った KMB がバイト単位で一致することも確認した。全履歴の JSON は一致した。両 salt で費用と提出 SHA が一致し、浮動小数点の誤差指標 error_1、error_2 にだけ最大約 $3.2\times10^{-17}$ の差があった。[親の再実行結果](parent) と [今回との直接比較](proofs/comparison.json) を保存した。

| 指標 | PR #700 | 今回 | 差 |
|---|---:|---:|---:|
| 1パスの厳密な期待 paid | 3,083.125 | 3,078.875 | −4.25 |
| Bank 0 | 227.125 | 226.875 | −0.25 |
| Bank 1、5、7、11 の各1本 | 218 | 217 | −1 |
| 公式 default 費用 | 238,931,532.08 | 238,770,117.42 | −161,414.66 |
| 公式 notebook-verification 費用 | 238,931,449.85 | 238,770,138.10 | −161,311.75 |
| 両者のうち高い費用 | 238,931,532.08 | 238,770,138.10 | −161,393.98 |
| ANGLE 最大幅 | 128Q | 128Q | 0 |
| 公式の全体量子ビット数 | 405 | 405 | 0 |
| HMR | 1,417 | 1,412 | −5 |
| 反応深度 | 1,094 | 1,094 | 0 |
| 命令数 | 652,694 | 659,470 | +6,776 |

他の10本、角度表、物理係数は変更していない。Bank 0 だけを入れ替えた[中間版](checks) は 3,082.875 paid で、両 salt の高い費用は238,921,932.59。Bank 1 の命令数が14,016増えたことが、全体の命令増加の主因だった。paid の削減と命令の短縮は別々に評価した。

## なぜ削れたか

- [Bank 0 の位相補正](bank0/README_ja.md) では、PR #700 で得た89次元の目標とタグ2本の復元を維持した。3本の測定結果のうち非零の7通りをすべて CCZ 1回で消す。末尾費用が平均9/8から7/8になった。
- [高位目標空間と失敗例](HIGH_ja.md) では、他4本の高位全体を134次元から133次元に縮め、先頭の目標を91次元にした。制御と既生成の関数が共有する有効な次元は45。69次元から先の解を旧条件で除外していたことを[階数で検査](proofs/factors.json)した。
- [Bank 7 の補間](twins/README_ja.md) では、分割制御を先に使い、二つの積を同時に満たすように短い87行のうち46行を変更。4本合計では197行を変更し、採用した2積に元の補間が合わない行と一致した。
- [算術繊維長方形論との対応](THEORY_ja.md) では、5本で4,973個の基本長方形と、四隅が存在する長方形全1,261,320個を直接照合した。基準行と基準列の値を含めて全1,219住所の30ビットも比較した。
- [ほか10本の探索](selector/README_ja.md) は未採用。末尾を固定した場合に単一の選択信号を除くには、修正集合にアフィン次元3以上が必要だった。中間値を自由に取る緩和での出力一致までで、実回路の削減には加えていない。

## 検証原票

[厳密検証](results/exact.json) が15本 × 1,219住所 × 2方向の36,570遷移について、出力、作業線、位相と測定履歴を検査した。[分岐集計](proofs/audit.json) では、paid に到達する測定変数を絞って分岐を数え、確率は3,078が1/8、3,079が7/8だった。[default](results/default.json) と [notebook-verification](results/notebook-verification.json) は各住所64回、各78,016 shots で PASS。標本平均は順に3,078.87456419と3,078.87510895。どちらも提出物の SHA-256 は厳密検証と同一だった。

- 提出 SHA-256 は `44aef1c08f449366ce9b37ce90ace19066c90977b92ab341e5adcf929410f076`。
- ZIP SHA-256 は `3e852ee6ce709b2f0436f1ac5004187a3552a73c02c6f784eda9154397bdc4bf`。

## 再現方法

Python 3.12、NumPy、配布版 KickMix 1.0.0 を使う。以下はこのディレクトリで実行する。replay.sh の第1引数には、PR #700 の展開先を使ってもよい。5本は保存した係数から作り直し、残る10本と NPZ をコピーする。空の出力先を事前に作る必要はない。

```bash
sha256sum -c results/zip.sha256
python -m zipfile -e Chemistry_3078_875_128Q.zip extracted
bash replay.sh extracted rebuilt
python -B validation/reference.py rebuilt
python -B validation/exact.py rebuilt > exact_check.json
cmp exact_check.json results/exact.json
bash proofs/recheck.sh rebuilt
```

[探索器の手順](solver/README_ja.md) にランクを選んで再探索する方法を記した。探索は打ち切りを伴う。上の再生手順はその成否に依存しない。

公式検証器とネイティブライブラリ、化学の参照データは同梱していない。再実行するには [ハッシュ一覧](validation/verifier.sha256) と同じ構成で validation の下に official_verifiers と runtime_native を配置する。validation/ANGLE/Validation に validation/exact.py と上で作った reference.u8 をコピーし、`bash validation/verify.sh rebuilt fresh_reports` を実行する。過去の検証手順との互換性を保つため、summary.json の比較元は3,105版、exact.json の delta_from_parent は3,124版のままである。上表は PR #700 からの差を直接計算した。
