# Chemistry ANGLE　全分岐で 3,068 paid・128Q

[PR #702](https://github.com/corcondor/gvqcc/pull/702) の先頭 c32ac788cc0efa357ae57aba4c43cf0e7c5b9ac2 を再検証し、Bank 0 の測定位相に必要だった平均 0.75 paid を消した。Bank 1、5、7、11 でも基底変換の CX を削減した。目標 3,050 まで残り 18 paid。Kaggle には提出していない。

[候補 ZIP](results/Chemistry_3068_128Q_verified.zip) · [全履歴検査](results/exact.json) · [default](results/official_default_64.txt) · [notebook-verification](results/official_nbv_64.txt) · [16ファイルの SHA-256](results/circuits.sha256) · [親の再検証](results/pr702/)

| 指標 | #702 再実行 | 今回 | 差 |
|---|---:|---:|---:|
| 期待実行 paid | 3,068.75 | 3,068 | −0.75 |
| 最大実行 paid | 3,069 | 3,068 | −1 |
| ANGLE 幅／全体幅 | 128／405 | 128／405 | 0 |
| default 費用 | 238,385,730.12 | 238,357,307.76 | −28,422.36 |
| notebook-verification 費用 | 238,385,798.73 | 238,357,307.76 | −28,490.97 |
| HMR／パス | 1,402 | 1,402 | 0 |
| 命令数 | 643,142 | 547,854 | −95,288 |
| 反応深度 | 1,103 | 1,098 | −5 |

提出形式の SHA-256 は `9c8a7cb279f13e156a523254f9d5f9bd4c9d67ceb462e00f316a22ca4c96d9da`。ZIP 自体は `5f307e8a404a9ba32386eaf1886710433f0cfde1a769a8e7cbf69f593d0a8e39`。両者は対象データが異なる。既存の exact.py が出す reference_sha256 と delta_from_parent は 3,124 paid を基準にした値である。表の差は #702 との比較。

## 採用理由

[Bank 0 の証明と 223 paid 案の検査](analysis/bank0.md) に消去順を記した。末尾38本を22本・11本・5本に分け、第1群と第2群の直後に、用済みの高位方向をそれぞれ測定した。未完の出力を含む生きた線で正逆2方向を同時に表し、2,438行の二次式を解いた。測定符号を Z と CZ だけで消せたため、全分岐で Bank 0 は224 paid。4本の復元は残している。

| Bank | paid | 幅 | 命令数 | 反応深度 |
|---:|---:|---:|---:|---:|
| 0 | 224 | 128 | 54,125 | 106 |
| 1 | 215 | 128 | 58,075 | 102 |
| 5 | 215 | 128 | 57,874 | 98 |
| 7 | 215 | 128 | 58,274 | 89 |
| 11 | 215 | 128 | 56,744 | 99 |

5本の基底変換を短くした試行では合計544,762命令、深度1,104になった。同じ paid・費用で深度をさらに6減らせる表の版を選んだ。親の実際の再生証明書では、Bank 1、5、7、11 は先頭35本、先取りなし、高位ランク92。Bank 0 のみ先頭34本、片側先取り、高位ランク91。#702 の概要表の記載と異なる箇所は証明書に合わせた。

## 追加探索と失敗の理由

1. [二つの完全行を分割](research_h130/README.md)した。Bank 1、5、7、11 とも 130 次元で全住所の表が一致し、積を必要時に作れると仮定した幅と位相条件も通った。Bank 1 では最初の92次元を具体的に生成した。次の38積のうち4本を構成し、残り34本は未完成。最初の追加では保持89次元から91次元の空間へ移る必要がある。
2. [低位3ビットの行ごとの平行移動](translation/README.md)でも高位130次元の表を構成した。完全行128本を保ち、混合積94組を全て再選択した。4 Bank とも最後の定数項を含め全1,219住所で一致した。保存順のままでは既存の先頭を17次元までしか保持できず、そこから生成を進める積も全131,068クラスで0件だった。
3. [残り10 Bank の例外列](analysis/application.md)では旧クラスを保つ再符号化で最低5種類が必要だった。さらに[最後の3住所の高位補間](analysis/high_lift.md)を26,214,400通り動かした。通常列の必要条件を通った1,821通りも例外列で全て落ちた。完全76行の頭部、通常列の混合空間、例外専用出力方向への制約がある。
4. [算術繊維長方形論の照合範囲と原稿索引](analysis/application.md) に全17部の用途と限界を記録した。全証明の逐語査読や Lean の再ビルドは行っていない。

二つの H130 は別々の表である。どちらも現段階では採用回路に含められない。仮に4本とも214 paid にできても合計3,064。3,050 へはさらに14 paid 必要になる。

## 再現手順

Python 3.12、NumPy、kickmix 1.0.0 を使用した。assert を有効にしてこのディレクトリから実行する。隣の [PR #702 ディレクトリ](../chemistry-h131-128q-20261224/) の ZIP と5本の replay JSON を使う。出力には新しいディレクトリを指定する。

```sh
python reproduce.py /tmp/chem3068-rebuilt
python solver/exact.py /tmp/chem3068-rebuilt
```

再生成した5 KMB と、引き継いだ10 KMB・submission.npz を一つずつ照合し、ZIP 展開物とのバイト一致も確認した。全15 Bank × 正逆2方向 × 1,219住所の36,570遷移で全測定履歴を代数的に検証した。これとは別に、公式 dfthcsos 検証器と指定の分子積分データで、各 salt 78,016 ショットを実行した。公式データは同梱していない。環境にある公式スクリプトのパスを VERIFY に指定するときのコマンドは以下のとおり。

```sh
python "$VERIFY" /tmp/chem3068-rebuilt --shots-per-address 64
python "$VERIFY" /tmp/chem3068-rebuilt --shots-per-address 64 --salt notebook-verification
```

追加研究では親 ZIP を展開して使用する。check.py の第2引数を省くと途中の積の一覧は書き出さない。

```sh
export PYTHONPATH="$PWD/solver"
export ANGLE_PARENT="$(mktemp -d)"
python -m zipfile -e ../chemistry-h131-128q-20261224/results/Chemistry_3068p750_128Q_verified.zip "$ANGLE_PARENT"
python analysis/audit_T90.py
python analysis/affine_check.py
python analysis/selector_audit.py
python analysis/high_lift.py
python translation/check.py
for k in 1 5 7 11
do
    python research_h130/check.py "$k" "/tmp/chem3068-jobs-$k.json"
done
```
