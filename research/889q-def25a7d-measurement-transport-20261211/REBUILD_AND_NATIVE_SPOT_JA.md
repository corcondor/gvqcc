# def25a7d の再生成と Native KickMix の先頭バッチ検査

元の絶版リンクに頼らず、保存済みの `a439183b` と `f8108a0e` の両 ZIP を入力として再生成した。両 ZIP の SHA-256 と非圧縮の親・子 SHA-256 は公開記録の値に一致した。子は 889Q、183,349,190 命令。

1. [親の復元手順](https://github.com/corcondor/gvqcc/blob/research/889q-4e7b92e7-recovery-ledger-20261211/research/889q-recovery-ledger-20261211/4e7b92e7.md)で `4e7b.kmb` を生成する。
2. `python3.12 rebuild_def25.py 4e7b.kmb def25a7d.kmb.zst` を実行する（NumPy、zstandard が必要）。親・子の非圧縮 SHA が一致しなければ出力しない。
3. `zstd -dc def25a7d.kmb.zst | sha256sum` で展開後の実ファイルを再照合する。非圧縮 SHA は `def25a7d4151738846b8aeacdb1adc38e45a93cc7567f29286af9a3f62f058cd`。この再圧縮物は 168,317,969 bytes、圧縮 SHA は `ad0e77ad886c0cad1dd90a9136c71346e102ddd751352e4b40d9c24edfc8b6a1`。圧縮 SHA の違いにかかわらず、展開後の回路は同一。

## Native KickMix 1.0.0

候補自身の SHA を使い、公式データ生成器・測定 seed の各 salt 先頭 256 ショットだけを stock KickMix で再生した。公式 102,400 件×2 ではなく、先行の独立 C++ 親子比較ともパネルが異なる。

| salt | 件数 | 平均 paid | 位相誤り | 症候・補助線・公開マスク誤り |
|---|---:|---:|---:|---:|
| default | 256 | 297,291.84375 | 12 | 各0 |
| notebook-verification | 256 | 289,666.93359 | 15 | 各0 |

`PYTHONPATH=<検証器とKickMixの場所> python3.12 native_spot.py def25a7d.kmb` で再実行できる。原票は `native-spot.jsonl`。先頭バッチですでに位相誤りがあり、採択条件は満たさない。新しい位相計算器や短縮復号器を足した結果ではない。Lean、公式全数、提出、マージ、公開バイナリ添付なし。
