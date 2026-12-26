# Chemistry ANGLE 3,105 paid・128Q

Bank 1・5・7・11 のすべてで高位138次元と混合積94個を両立した。1本あたりの計算は (138−14) + 4 + 94 = **222 paid**。4本とも実KMBで検証した。公式検証器での費用は両 salt とも **239,761,865.87495688** で、目標の2.4億を238,134.13下回った。Kaggleへの提出は行っていない。

[実KMB 15本と submission.npz](Chemistry_3105_128Q_verified_dfthcsos.zip) · [研究ノート](README_ja.md) · [同じ188次元でも成功と失敗が分かれる理由](WHY_ja.md) · [検証集計](proof/summary.json)

## 比較

| 指標 | [PR #697](https://github.com/corcondor/gvqcc/pull/697) | 今回 | 差 |
|---|---:|---:|---:|
| ANGLE 片道 paid | 3,113 | 3,105 | −8 |
| ANGLE 最大幅 | 128Q | 128Q | 0 |
| 総量子ビット数 | 405 | 405 | 0 |
| 総 Toffoli | 12,648 | 12,632 | −16 |
| HMR 片道 | 1,442 | 1,438 | −4 |
| 反応深度 | 1,170 | 1,121 | −49 |
| 命令数 | 983,244 | 871,308 | −111,936 |
| 費用 | 240,065,554.12 | 239,761,865.87 | −303,688.24 |

差は丸め前の値から計算した。変更は次の4本だけ。残り11本と submission.npz はPR #697とバイト単位で同一。角度表と物理係数を引き継いだ。前回の別実験で報告された3,109 paid版はこの再現に使っていない。集計の3109比は当時の報告値との差である。

| Bank と再生成用JSON | 幅 | paid | 反応深度 | 命令数 | HMR |
|---|---:|---:|---:|---:|---:|
| [1](certificates/bank1.json) | 128 | 222 | 98 | 136,582 | 128 |
| [5](certificates/bank5.json) | 128 | 222 | 102 | 130,562 | 128 |
| [7](certificates/bank7.json) | 128 | 222 | 88 | 141,322 | 128 |
| [11](certificates/bank11.json) | 128 | 222 | 100 | 131,312 | 128 |

## 成功を分けた条件

- 210次元の中に22次元の双対空間を選び、最初の90組を2種類の行列で同時に独立にした。補完する4組を足すと188列になる。[前半の実験](p22/README_ja.md)
- 188列の張る空間が同一でも、短い繊維上の積を補えるかは変わる。Bank 11 では4組の交換で、9行を同時に補う選択数が0から320に増えた。[厳密な解数](compare.json)
- 先頭31組の選択と積の同時生成、末尾で消去を可能にする2方向の保持を組み合わせた。回路の各段階で必要な次元を最大99に抑えた。[検算結果](audit.json)
- 各時点の基底を物理線の座標で簡約した。同じ積を同じ順で生成する密な基底の版と比べ、4本合計168,689命令を省いた。上の表の差はPR #697との比較なので基準が異なる。[対照実験](ablation.json)

## 再現

Python 3.12 と NumPy を使用。リポジトリのこのディレクトリから次を実行する。親ZIPは隣の chemistry-3113-128q-dualflag-domino-20261223 にある。親ZIPの場所を指定する場合は `--parent PATH` を追加する。

```sh
python3 -B reproduce.py --out rebuilt
(cd rebuilt && sha256sum -c ../proof/circuits.sha256)
```

再生成では乱択探索を実行しない。保存した生成順と制御を使って4本を組み立て、全15本を正逆に検算し、16ファイルのハッシュを照合してから rebuilt と rebuilt.zip を作る。成果物の比較は ZIP 内のファイルごとに行う。圧縮ライブラリの違いで ZIP のハッシュだけ変わることがある。再探索の手順は [研究ノート](README_ja.md) にある。

## 公式検証

- [V9 exact](proof/exact.json) は 15 × 1,219 × 2 = 36,570 遷移と全測定履歴に合格。原票の delta_from_parent は3,124基準で、PR #697からの差は [summary.json](proof/summary.json) の delta_paid_from_697 を参照。
- [default](proof/default.json) と [notebook-verification](proof/notebook-verification.json) は各1,219住所 × 64ショット、計156,032ショットに合格。両者の入力ダイジェストはV9と一致。
- 別途、[1本置換](parts/one/summary.json) で3,111 paid、[3本置換](parts/three/summary.json) で3,107 paidを測定した。
- 公式検証器、V9、KickMix本体と外部の計算用データは同梱していない。[環境一覧](runtime/verifier.sha256) にあるファイルを runtime 配下に置いた環境では `bash runtime/verify.sh rebuilt new_results` で再検証できる。

検証対象ダイジェストは `fb1196c1d03138591c8a25c28eb150221d349aeb307fa6050b6b14199a3c6121`。配布ZIPの SHA-256 は `c38a313575bd9cdb0dde7c4cd5c536c2697db5b1b9f18993cdd3d81996a07f00`。

今回示したのは4本の構成可能性である。222 paid の最小性や、一般の量子回路の最適性は未証明。
