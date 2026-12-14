# InvSqrt36 1,398.750 paid: 研究ノートと再現ソース

[研究ノート：95状態の観測条件、実命令位置、作業線と測定位相](METHOD_384_JA.md)

- 期待費用 **58,890.268456**、36Q・一般角回転33・平均T=5。候補 SHA-256 は `5be290d077eb392bfcf62ca71ab6c84dc1344429f3669da166a0a31ac8904248`。
- 全3,133,452入力・全形式HMR履歴でデータ・相対位相・回転等価。祖先 `e23f6231` との独立65,536ショット比較も一致。掲載時点でこの候補の公式両saltは実行中。Kaggle未提出。
- 先行 `f6aeed97`（1,399.125 paid）は公式両saltでPASS。中間 `3d219375`（1,399.000 paid）は記号・独立比較のみ。検証区分を混同しない。

## ビルド・検証

[公開済みの 1,400.000 paid 親KMB](https://raw.githubusercontent.com/corcondor/gvqcc/cf5e05b53d36e61a3a0bf2c2b07146f284c6f255/research/invsqrt-astra-notes/astra-e7a53210/invsqrt36_1400_0000_T5.kmb) を `parent.kmb` として作業ディレクトリに置く。親SHA-256 は `e7a5321047da7dfc655d6cd6c81c8376dfd01146e95a9d185191ee6a34c96edb`。Python 3.12、NumPy、KickMix 1.0.0 を使用。assert は無効化しない。

```sh
python kq270Build.py parent.kmb child269.kmb
python kq333Build.py child269.kmb child333.kmb
python kq364Build.py child333.kmb child364.kmb
python kq367Build.py child364.kmb child367.kmb
python kq384Build.py child367.kmb child384.kmb

python kq270Proof.py parent.kmb child269.kmb
python kq333Proof.py child269.kmb child333.kmb
python kq364Proof.py child333.kmb child364.kmb
python kq367Proof.py child364.kmb child367.kmb
python kq384Proof.py child367.kmb child384.kmb
python audit384.py
```

各ビルダーは比較親と生成物のハッシュを照合する。下記の中間生成物はビルドで作るもので、このディレクトリには置いていない。

| ビルド | 生成物 | SHA-256先頭 | 期待 paid |
|---|---|---|---:|
| [270](kq270Build.py) | child269.kmb | bcacfa395bab2aad | 1,399.5000 |
| [333](kq333Build.py) | child333.kmb | e23f623183a53697 | 1,399.3125 |
| [364](kq364Build.py) | child364.kmb | f6aeed978ddf5f00 | 1,399.1250 |
| [367](kq367Build.py) | child367.kmb | 3d219375c2986e0a | 1,399.0000 |
| [384](kq384Build.py) | child384.kmb | 5be290d077eb392b | 1,398.7500 |

[範囲制限・次数の監査コード](audit384.py) は到達状態から必要な95行を再抽出する。[積の探索コード](kq383.py) と [射影表](projection333.json) も同梱した。ここに含むのはビルド・全域記号検証・到達表監査のソースで、候補KMB、ネイティブ比較用の標本ファイル、公式原票は含まない。

関連ノート：[1,399.3125の混合差分と測定順](../2026-12-15-1399-3125-mixed-difference-ja.md)。
