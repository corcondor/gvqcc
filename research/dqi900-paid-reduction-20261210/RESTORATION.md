# 900Q全DQI回路の復元修正と公式検証

測定対象の移送を外した `ecc4edfd` は、公式検証の既定saltで復元誤り0件、Notebookで1件でした。両saltの位相誤りは0件でした。全回路は900Q・248,226,140命令です。命令上限は268,435,456です。

## 公式検証

元の70症候と公開マスクから、位相と復元済みの症候・補助線・公開マスクまでを公式検証器で検査しました。各回路自身の非圧縮SHA-256から、saltごとに102,400ショットの入力と測定seedを生成しました。位相誤りは復元に成功したショットで集計しています。平均実行paidは、1ショットあたりに実行されたCCX、CCZ、CSWAPの合計です。検証に使用したのはKickMix 1.0.0です。 [公式検証器](source/base/work/guarded-uncompute/prior/verify_submission_dqi.py)

| 全回路 | 命令数 | salt | ショット数 | 復元誤り | 位相誤り | 平均実行paid | 判定 |
| --- | ---: | --- | ---: | ---: | ---: | ---: | --- |
| `db322b23` | 248,226,056 | 既定 | 102,400 | 21 | 0 | 315,795.67 | PASS |
| `db322b23` | 248,226,056 | `notebook-verification` | 102,400 | 22 | 1 | 315,799.53 | PASS |
| `ecc4edfd` | 248,226,140 | 既定 | 102,400 | 0 | 0 | 315,821.71 | PASS |
| `ecc4edfd` | 248,226,140 | `notebook-verification` | 102,400 | 1 | 0 | 315,823.19 | PASS |
| `20156fae` | 149,019,937 | 既定 | 102,400 | 1 | 1 | 315,826.46 | PASS |
| `20156fae` | 149,019,937 | `notebook-verification` | 102,400 | 1 | 0 | 315,826.24 | PASS |

両saltで復元誤り0件の研究目標は未達です。今回の検証は、公式の両saltと公式で失敗したバッチの再現に限りました。 [移送版の公式原票](receipts/restoration/db322b23.official.json) · [復元修正版の公式原票](receipts/restoration/ecc4edfd.official.json) · [64乗版の公式原票](receipts/restoration/20156fae.official.json) · [バッチ原票と再現データ](receipts/restoration/receipts.zip)

## 修正箇所と同一入力での比較

測定で補助線を消去する処理では、後続回路が使う値を書き戻す必要があります。元の回路は測定後の $Y$ に $Y\oplus X_{\mathrm{old}}\oplus Z$ を書き戻します。`db322b23` は測定先の移送に伴いこの処理を省いていました。後続の $Y$ と元の回路が一致する条件は $X_{\mathrm{old}}=Z$ です。測定先の移送に起因する既存の反例では、この条件が崩れます。 [移送箇所の監査](MEASUREMENT_TRANSFER.md#公式で発生した復元誤りの再現)

`ecc4edfd` は `1b924188` の測定対象と書き戻しを使用します。命令列では、Gray符号の比較交換で既に0のフラグを再度0にする2,465,134命令、公開マスクを恒等変換で読み直す98,280命令、参照前に上書きされる初期化1命令を除きました。`db322b23` からは84命令増です。

`db322b23` で誤りが出た44バッチ（11,264ショット）を、同じ入力・測定seedで `1b924188` に再生しました。復元誤りは43件から1件に減り、位相誤りは1件でした。この比較で移送なしの回路は、1ショットあたり約24 paid増えました。公式表の平均paidはそれぞれの回路のSHAから得た別の入力で測っています。 [同一入力の再現原票](receipts/restoration/transfer_replay.json)

`ecc4edfd` のNotebookで残った1件は、共通祖先 `7c92559a` でも同じ411本の症候線に差が出ました。祖先で復元誤りが再現した4例では、差分症候の最小漸化式の特性多項式がいずれもGF(4096)上の既約二次式の平方でした。元の復号器でこの差分を生む処理の修正は未完了です。 [祖先での再現と差分症候](receipts/restoration/residual_recurrences.json)

## 64乗座標の検証

`20156fae` は位置の指数 $j$ を $64j\pmod{4095}$ に移し、振幅を $a^{64}$ に変換します。症候も $S_k^{64}$ に変換し、公開マスクには振幅変換の逆転置を適用します。GF(4096)上で64乗を2回適用すると恒等写像になります。回路の最後で症候の座標と公開マスクを戻します。既知の4件は同じ入力・測定seedで復元しました。自身の公式入力では復元誤りが各saltで1件あり、既定saltでは位相誤りも1件ありました。 [座標変換の導出](THEORY.md) · [64乗版で残った復元誤り](receipts/restoration/frobenius_error_recurrences.json)

## 回路の非圧縮SHA-256

| 回路・系譜 | SHA-256 |
| --- | --- |
| 共通の祖先 `7c92559a` | `7c92559ac62607158deeb4c92766d4eaf6bb28001fa8a74f1c5bda6abdc986bd` |
| 測定対象と書き戻しの基準 `1b924188` | `1b924188b2df2eb8de5707c3bb4c6a88d752a1a352d828597fcc2d04487eac3b` |
| 移送版 `db322b23` | `db322b23f47c4f4fd10dbfbd3366166e64df4407da7a1c0d55a7d860e9f265a6` |
| 復元修正版 `ecc4edfd` | `ecc4edfdc6e93298b182f330f333353a0947f9e9313ea9f51340134c7fa23cc0` |
| 64乗版 `20156fae` | `20156faeee9106ed0c6a9e4fe9c14b491c22cdbdaa1a55368231e7a252dee6fc` |

## 全KMBのダウンロード

公式検証で使用した2本を、GitHubの研究用プレリリースに添付しました。展開後のSHA-256は上表のとおりです。

- [復元修正版 ecc4edfd の全KMB](https://github.com/corcondor/gvqcc/releases/download/dqi900-restoration-ecc4edfd/GVQCC_900Q_ecc4edfd.kmb.zst)
- [64乗版 20156fae の全KMB](https://github.com/corcondor/gvqcc/releases/download/dqi900-restoration-ecc4edfd/GVQCC_900Q_20156fae.kmb.zst)
- [圧縮ファイルのSHA-256](https://github.com/corcondor/gvqcc/releases/download/dqi900-restoration-ecc4edfd/SHA256SUMS.txt)

[測定と書き戻しの基準回路を復元する差分](deltas/GVQCC_900Q_guarded_projection_17_delta.zip)
