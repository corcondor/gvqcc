# 889Q `10db553c` の復元記録

`10db553c` は889量子ビット、320,595古典ビット、216,296,137命令。元の非圧縮KMBのSHA-256は `10db553ca3717d4ef266d0f76f1dd1f7cb8ea8531fd7712dba0221cc23685b93`。元の配布用ZstandardファイルのSHA-256は `ffc1561a8384c3e392a6e12ca74bec182d7e4d60789c967dde4460641f248d22`。

再構築コードと差分を回収し、`b99c6141 → 0414dcc9 → 61c77130 → 89f5b003 → 10db553c` の手順を保存した。`10db553c` のアーカイブに含まれる87ファイルのSHA-256が付属のマニフェストと一致した。`bb54dff3 → d5ede444` のZstandard差分は、`0414dcc9` から抽出するD35部分を辞書に用いる。

復元キットのSHA-256は `c9fd62269a0c95edecbc8edf8e5f311e1efa859160fcb0c7d384237206fdfec5`。次のいずれかの完全KMBを入力にする。`10db553c` 本体を入力した場合はSHA照合だけを行う。[復元コード・差分・監査原票](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_10db553c_rebuild_chain.zip)

| 完全KMB | 展開後のSHA-256 |
| --- | --- |
| `b99c6141` | `b99c61417dcb39673ffa9ffc8f1a5467f0e521765cb78517c69694b6c3501e57` |
| `0414dcc9` | `0414dcc9078cdc7b6b23304e23301f66af470e91ca0eda8053d13c9a0c2ea7a9` |
| `61c77130` | `61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85` |

```powershell
python recover_10db553c.py GVQCC_889Q_61c77130.kmb.zst GVQCC_889Q_10db553c.kmb.zst
```

Python 3.12、NumPy、zstandardを使う。`b99c6141` と `0414dcc9` から再構築するときはZstandard CLIも必要。入力と最終出力の展開後SHA-256を照合する。

## 公式原票の照合

保存済み800バッチを監査し、`10db553c` のSHAと両saltから独立に導出した全800組の入力seed・測定seedが一致した。

| salt | ショット | 復元・作業線・マスク誤り | 位相誤り | 平均実行paid | 判定 |
| --- | ---: | ---: | ---: | ---: | --- |
| 既定 | 102,400 | 各0 | 7,222 | 283,960.6340 | FAIL |
| `notebook-verification` | 102,400 | 各0 | 7,189 | 283,853.2438 | FAIL |

実KMBの配布記録を確認し、元の作業チャットに完全SHA-256を指定して、`10db553c` または表の基準KMBの回収を依頼した。この記録の作成時点で復元コード、差分、原票の取得と照合が済んでいる。完全KMBの回収・再生成は進行中。
