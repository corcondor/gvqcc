# Chemistry 3,084.125 paid・ANGLE 最大128Q

2026年12月23日、FeMoCo の dfthcsos 回路。全測定履歴で 3,083〜3,085 paid。公式検証器をローカルで実行し、二つの salt とも合格した。Kaggle への提出は行っていない。

[検証済み ZIP](Chemistry_3084_125_128Q.zip) に KMB 15 本と submission.npz が入っている。[高位空間の分析](HIGH_ja.md) と [算術繊維長方形論との対応](THEORY_ja.md) を併記した。

| 検証 | 片道の実行 paid | 公式費用 | 対象 |
|---|---:|---:|---|
| [厳密検証](results/exact.json) | 24,673 / 8 | — | 36,570 遷移・全測定履歴 |
| [default](results/default.json) | 3,084.1253012202624 | 238,969,440.80703294 | 78,016 shots |
| [notebook-verification](results/notebook-verification.json) | 3,084.1223979696474 | 238,969,330.59664905 | 78,016 shots |

最大幅 128Q は ANGLE の値。公式評価器の全回路は 405 qubits。paid の期待値は測定ビットの論理式から厳密に計算した。二つの標本平均にはわずかな差がある。[全分岐の集計](analysis/audit.json) では 3,083 が 1/8、3,084 が 5/8、3,085 が 1/4 となる。

## どこで減ったか

| 対象 | [直前の結果](intermediate/parent.json) | 今回 | 差 |
|---|---:|---:|---:|
| Bank 0 | 231.4375 | 228.125 | −3.3125 |
| Bank 1、5、7、11 | 各 219 | 各 218 | 計 −4 |
| ほかの10本 | 1,984 | 1,984 | 0 |
| 合計 | 3,091.4375 | 3,084.125 | −7.3125 |
| 両 salt の高い方 | 239,247,006.9969422 | 238,969,440.80703294 | −277,566.19 |
| 反応深度 | 1,085 | 1,078 | −7 |
| HMR 命令数 | 1,425 | 1,418 | −7 |
| 全命令数 | 651,774 | 653,172 | +1,398 |

Bank 0 で 227 paid の回路は得ていない。227 は条件付きの位相補正を入れる前の固定部分で、補正の平均は 9/8。先に 4 Bank を 219 から 218 に下げたため、合計では 3,087 を越えずに済んだ。比較は同じ角度表・同じ submission.npz を使っている。[PR #699](https://github.com/corcondor/gvqcc/pull/699) の 3,105 paid からは −20.875 paid、公式費用は約 −792,425.07。

## 途中結果と追試

| 段階 | paid | 公式費用の高い方 |
|---|---:|---:|
| [Bank 0 の最初の統合版](intermediate/rep0/summary.json) | 3,088.375 | 239,130,841.85 |
| [Bank 1、7 を各218に変更](intermediate/duorep/summary.json) | 3,086.375 | 239,054,749.73 |
| [Bank 0 の測定を一つ遅らせた版](intermediate/smallrep/summary.json) | 3,086.125 | 239,045,376.98 |
| [さらに Bank 5、11 も各218に変更](results/summary.json) | 3,084.125 | 238,969,440.81 |

Python 3.12、NumPy、配布版の KickMix が使える環境で次を実行する。保存した係数だけで変更した5本を生成でき、コンパイラは不要。残り10本と角度データには ZIP または直前の 3,091.4375 版を使う。

```bash
sha256sum -c zip.sha256
python -m zipfile -e Chemistry_3084_125_128Q.zip extracted
bash replay.sh extracted replayed
python -B validation/reference.py replayed
python -B validation/exact.py replayed > exact_check.json
diff -u results/exact.json exact_check.json
python -B analysis/audit.py replayed > audit_check.json
diff -u analysis/audit.json audit_check.json
python -B analysis/cuts.py replayed > cuts_check.json
diff -u analysis/cuts.json cuts_check.json
```

[replay.sh](replay.sh) は5本の再生成後に無駄な命令を除き、16ファイルを [SHA-256 一覧](results/circuits.sha256) と照合する。直前版から全件一致を確認した。reference.py は固定した SHA-256 と一致した表だけを参照表として展開する。

公式検証器本体・ネイティブライブラリ・外部の化学データは同梱していない。両 salt を再検証する場合は [検証器のハッシュ一覧](validation/verifier.sha256) に従い、validation の下に official_verifiers、runtime_native、ANGLE/Validation を用意する。上で使った exact.py と reference.u8 を ANGLE/Validation に配置し、`bash validation/verify.sh replayed fresh_reports` を実行する。summarize.py の親は PR #699、exact.py の基準はさらに前の 3,124 版。上の差分表だけは 3,091.4375 版と直接比較した。

## 探索を追う場合

- [Bank 0](search0) は選んだ33組、対にした積、高位補間の途中結果を含む。ANGLE_PARENT に展開先の絶対パスを指定し、`bash search0/synthesize.sh fresh_zero` で補間の再選択から探索する。先頭の組の選定は plan.py、対応する積は pilot.py、短い繊維への拡張は extend.py で追える。
- [Bank 1、5、7、11](cube/method_ja.md) は cube で make の後、`bash batch.sh 7` のように起動する。5・7・11 の採用版は最初の幅を1方向増やす。5・7 の 127Q 版も [別の係数](analysis) で追試できる。
- 探索には GCC、C++17、OpenMP、AVX-512 対応環境を使用した。探索には打ち切りがあり、並列の順序でも結果が変わり得る。上の再生成手順は探索の再成功に依存しない。
- [Bank 4、6、8](entry/README_ja.md) の検討は未採用。出力が一致しても生成できない高位空間の例を保存した。

ZIP SHA-256 は `cbe0abeba1b66bdcbf94d8ff495f6f629147ed527e0bb8895e9be2ad934cc895`。公式評価器での提出物の識別値は `906a73f815d1f6253552aba0a84e9bcf44974f1aad9f26a1f6f3eec89a9dc827`。
