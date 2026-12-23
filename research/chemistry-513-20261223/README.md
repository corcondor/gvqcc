# Chemistry 3,091.4375 paid・ANGLE 最大 128Q

2026年12月23日。FeMoCo の dfthcsos 用。Kaggle には未提出。

**[検証済み ZIP](Chemistry_3091_4375_128Q.zip)** に15本の angle_k_*.kmb と submission.npz を直下に収録した。[全ファイルのハッシュ](results/circuits.sha256) と [集計](results/summary.json) を添えた。

| 検証 | 片道 paid | 公式費用 | 判定 |
|---|---:|---:|---|
| [全入力・全測定履歴](results/exact.json) | 49,463 / 16 | — | 36,570 遷移 PASS |
| [default](results/default.json) | 3,091.436859105825 | 239,246,995.0757307 | 78,016 shots PASS |
| [notebook-verification](results/notebook-verification.json) | 3,091.437173143971 | 239,247,006.9969422 | 78,016 shots PASS |

128Q は ANGLE 各回路に対する制約。公式評価全体は 405Q。15 本で 651,774 命令、反応深度 1,085、片道 1,425 HMR。各 salt は 1,219 住所に各 64 ショット。全履歴検査は 1,219 住所 × 15 Bank × 正逆 2 方向で行った。

Bank 0 では測定で費用が分岐する。全体の片道 paid は 3,090、3,091、3,092 のいずれかで、確率は順に 1/16、7/16、8/16。**最悪でも 3,100 未満**で、3,091 ちょうどという見積もりには期待値で 7/16 届かない。

- ZIP SHA-256 は `10d6213c352001df52400640545e27e2e220f200fa7b70465c03a3f6d44844bf`。
- 検証器による submission SHA-256 は `b74004d88bb013e1d1b0921df1d58dd04415d20654068c379bf3e0506b97c4b8`。

## どの変更が効いたか

| Bank | PR #699 | [直前の版](../chemistry-128q-joint-20261223) | 今回 | 今回の命令数 |
|---|---:|---:|---:|---:|
| 0 | 233 | 231.5 | 231.4375 | 74,440 |
| 1 | 222 | 221 | 219 | 83,227 |
| 5 | 222 | 221 | 219 | 81,092 |
| 7 | 222 | 221 | 219 | 75,335 |
| 11 | 222 | 221 | 219 | 74,918 |
| 残り10本 | 1,984 | 1,984 | 1,984 | 262,762 |
| 計 | 3,105 | 3,099.5 | 3,091.4375 | 651,774 |

[PR #699](https://github.com/corcondor/gvqcc/pull/699) の費用 239,761,865.87495688 と比べ、今回の高い側で 514,858.87801468 低い。経路は二つある。#699 の4本は高位 137、混合 95。こちらで実際に入力として使った [3,105 版](https://github.com/corcondor/gvqcc/tree/04bad74bd7956bb75fe224fa5922d81bd6b71669/research/chemistry-h138-m94-20261223) は高位 138、混合 94。同じ paid でこの4本のバイナリが異なるため、[集計コード](validation/summarize.py) の parent_sha256 は後者を指す。今回は4本とも高位 135、混合 94 に再合成した。角度表は保持した。

1. [Bank 0](bank0/README_ja.md) は、末尾での再生成を最初に必要な測定結果まで遅らせた。旧4本と統合した [中間版](interim/summary.json) は 3,099.4375 paid。227 paid の Bank 0 は使っていない。
2. [探索と比較実験のノート](WHY_ja.md) に、先頭31組で止まる原因、32組と片側制御を選んだ理由、2本の積を同時に決める方程式、末尾まで残す1方向の効果を記した。[積の合成と実行順序](emitter/method_ja.md) には整理前の各 KMB の寸法と命令数を記した。
3. [整理前](uncompressed/summary.json) の 718,156 命令から [重複を消去](prune.py) して 66,382 命令を省いた。間の操作と交換できる X、CX、Z、CZ の組に限り、同じ条件のものを消した。期待 paid・幅・深度は同じ。両版を別々に検証し、費用の標本差は追加の paid 削減に算入していない。

## 再現

通常は ZIP を展開し、そのディレクトリを入力にする。Python 3.12、NumPy、KickMix 1.0.0 を使用した。assert を有効にしてこのディレクトリから実行する。出力先には新規のディレクトリ名を指定する。

```bash
python -m zipfile -e Chemistry_3091_4375_128Q.zip extracted
bash replay.sh extracted replayed
ANGLE_PARENT="$PWD/extracted" python -B compare.py > check.json
cmp check.json comparison.json
```

[replay.sh](replay.sh) は Bank 0 と4本を [保存した証明書](cert) および [Bank 0 の証明書](bank0/b1.json) から生成し、残り10本と角度表を引き継ぐ。整理後に16ファイルすべての SHA-256 を照合する。ZIP からの再生成と全ファイルの一致を確認済み。

探索段階も再現する場合は [rebuild219.sh](rebuild219.sh) を使う。保存した双対制約を起点に、混合積、先頭基底、補間、末尾、実 KMB の順に組み立てる。出力は命令整理前の KMB で、最後に対応するハッシュを照合する。対象 Bank は 1、5、7、11。C と C++17、GNU make、OpenMP、AVX-512 が必要。処理系や走査順が違うと探索結果が変わり得る。証明書からの再生成にコンパイラは不要。

```bash
bash rebuild219.sh extracted 5 run5
```

公式検証を追試する場合は [validation](validation) のスクリプトを配布検証器が置かれたディレクトリへコピーし、[verifier.sha256](validation/verifier.sha256) の相対配置に合わせる。外部の公式検証器本体、参照データ、ネイティブライブラリは同梱していない。

```bash
bash validation/verify.sh extracted new_reports
```

上記の例では validation の直下に ANGLE、official_verifiers、runtime_native があるとする。別の配置にコピーした場合はスクリプトのパスを合わせる。
