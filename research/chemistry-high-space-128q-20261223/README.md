# Chemistry / ANGLE 3,078.25 paid、128Q

[検証済みZIP](Chemistry_3078_250_128Q.zip) に15本の KMB と submission.npz を収録した。今回の目標3,069 paidまで、期待値であと9.25。Kaggle への提出はしていない。

[前回の3,078.875版](https://github.com/corcondor/gvqcc/tree/5490928f87ff7342774a463e6b060120c8af4fe9/research/chemistry-h133-128q-20261223)と比べ、Bank 0 だけを226.875から226.25へ変更した。残り14本はバイト単位で同じ。物理係数 W と H2_I も更新した。角度語は同一。

| 指標 | 前回 | 採用版 |
|---|---:|---:|
| ANGLE 実行 paid 期待値 | 3,078.875 | 3,078.25 |
| 最大 paid | 3,079 | 3,079 |
| 公式 default | 238,770,117.42 | 238,746,373.94 |
| 公式 notebook-verification | 238,770,138.10 | 238,746,381.48 |
| ANGLE 最大幅 | 128Q | 128Q |
| 公式総量子ビット数 | 405 | 405 |
| HMR | 1,412 | 1,412 |
| 反応深度 | 1,094 | 1,090 |
| ANGLE 命令数 | 659,470 | 661,714 |

両 salt の高い方で23,756.62減少。命令数は2,244増加した。確率分岐は3,077が1/8、3,078が1/2、3,079が3/8。[KMBからの直接集計](proofs/audit.json)も期待値12,313/4と一致する。

## どの変更が効いたか

| Bank 0 の変更 | 全体 paid | 前段との差 | 同じ旧係数での公式費用の高い方 |
|---|---:|---:|---:|
| [親](parent/exact.json) | 3,078.875 | — | 238,770,138.10 |
| [分割制御を必要な測定結果でだけ作り直す](bank0/README_ja.md) | 3,078.750 | −0.125 | 238,765,333.37 |
| [末尾38組中の8組を変更](bank0S/README_ja.md) | 3,078.625 | −0.125 | 238,760,682.15 |
| [7積を2本の測定後に移して位相補正にも使う](final0/README_ja.md) | 3,078.250 | −0.375 | 238,746,436.79 |

高位目標は89次元を維持した。分割制御を途中で消し、34組目から必要な高位46積を再合成した。末尾で出力を $d\mapsto d+uv$ と更新する前後に条件付き CZ を挟むと、符号指数に $dw+(d+uv)w=uvw$ が残る。これを使って3本中2本の測定位相を補正した。最後の補正が必要な確率は1/2、分割制御の復元が必要な確率は3/4。固定費225との和は226.25になる。

[物理係数の実験](physics/README_ja.md) では、公式精度を維持しつつ実効係数を46.8654692130034から46.86546819436268へ下げた。最終回路と同じ期待 Toffoli 数で評価した分は約5.19。標本の費用差には提出物の変更による測定分岐のばらつきが含まれる。3,078.75版では実際に標本費用が上がった。[全7組の比較](comparison/ablation.json)には不採用の組合せも含めた。誤差1、誤差2とも0.020の制限に非常に近いので、係数ファイルの丸め直しに注意する。

## 次の探索で固定してはいけないもの

- [長方形差分と末尾の下界](THEORY_ja.md) に7,888,725通りの調査と、先頭33組を固定したすべての38組末尾に対する証明をまとめた。二次式の閉包に分割制御から1方向だけ足す方式は最大87次元で、必要な90次元に届かない。
- [高位131次元の試作](high/README_ja.md) では、出力と仮の幅を満たしても生成が止まる4例を特定した。生成時に最上位ビットを混ぜた別案は、1方向の追加を許すと71次元まで進んだ。目標91次元の残り20方向と消去が未解決。
- [ほか10 Bank](selector/README_ja.md) では、以前の末尾と指定した修正方向で出力が合う行マスクの組合せを全て除外した。これらの研究案は採用回路の削減に含めていない。

## 検証と再生成

[全測定履歴・全36,570遷移](results/exact.json)、[default](results/default.json)、[notebook-verification](results/notebook-verification.json) は全て PASS。公式はそれぞれ1,219住所 × 64 shots。提出 SHA-256 は3原票で一致。

- 提出 SHA-256 は `79f40aca7c34097ee190f4ab47a68e3501fdf2f2e1104655ca83b43631affca1`。
- ZIP SHA-256 は `0c15f8a6e34ec6c5906564b24aa152f598aca75bccc06216c60fe466e2c99817`。

Python 3.12、NumPy、配布版 KickMix 1.0.0 を用意する。このフォルダで次を実行する。replay.sh の入力は親版の展開先でもよい。実際に両方から再生して全16ファイルの SHA-256 が一致した。証明の一括検査には C++17 も使用する。

```bash
sha256sum -c results/zip.sha256
unzip -q Chemistry_3078_250_128Q.zip -d candidate
bash replay.sh candidate rebuilt
bash proofs/check.sh rebuilt
```

公式検証の再実行には、[ファイル一覧](validation/verifier.sha256)に合わせて validation/official_verifiers と validation/runtime_native に配布物を置く。公式 verify.py の SHA-256 は 0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d。公式検証器は変更していない。独自の全履歴検査は、旧 NPZ に固定した状態で係数更新を正しく拒否したため、採用した NPZ の SHA-256 に固定し直した。角度表の固定値と位相・作業線・出力の検査は共通である。

```bash
python -B validation/reference.py rebuilt
mkdir -p validation/ANGLE/Validation
cp validation/exact.py validation/reference.u8 validation/ANGLE/Validation/
bash validation/verify.sh rebuilt fresh_reports
```

過去の検証との互換性のため、summary.json は3,105版を、exact.json の delta_from_parent は3,124版を比較元にしている。ここでの前回比は parent と results を直接比較した値である。
