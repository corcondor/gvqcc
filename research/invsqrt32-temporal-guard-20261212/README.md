# 逆平方根の位相回路で、2時点の差分と4組の補正を1本の線に集める

原回路の作者は Syed Asad Ali。変更の系譜は [NOTICE](NOTICE) と [ライセンス](LICENSE.txt) に記した。

**36量子ビット、32精密回転で両saltを通過した。** [実回路](invsqrt.kmb) は、従来の32回転版より補正の追加費用を平均17 paid減らした。33回転の親回路より総費用が高いので、研究用に保存する。Kaggle未提出。

## 検証結果

1から3,133,452までの全入力に各64ショット。各saltで200,540,928ショット。公開検証器をローカルで実行し、回路ハッシュとsaltからseedを導出した。比較2行は[同じ親を使う前回の記録](https://github.com/corcondor/gvqcc/tree/16377997077c5947b983e9dd41b97df044b674f8/research/invsqrt32-measured-parity-20261212/verification)を再掲した。費用は小さいほど良い。

| 回路 | 精密回転 | 平均paid（空salt） | 空saltの費用 | notebookの費用 |
|---|---:|---:|---:|---:|
| 親 f5d4cad3 | 33 | 1,432.7506 | [60,109.7920](receipts/parent_default.json) | [60,109.7651](receipts/parent_notebook.json) |
| 先行4組 38532eef | 32 | 1,522.2520 | [63,950.9588](receipts/previous_default.json) | [63,950.7823](receipts/previous_notebook.json) |
| 今回 fb202010 | 32 | 1,505.2504 | [63,338.8969](verification/default.json) | [63,338.9340](verification/notebook.json) |

回転を減らしても、合成に配分できる誤差が小さいと費用は増える。今回の最小位相余裕は先行4組版と同じ 1,318,992 × 2⁻⁶⁴ 周（約7.15027 × 10⁻¹⁴ 周、x = 12,998）。最大誤差比は 0.9999736084（x = 484）。親との差は補正用の72.5 paidと回転合成の約17.20 Toffoli相当でほぼ説明できる。空saltで親より3,229.10高い。

## 何を変えたか

[前回の時間方向の探索](https://github.com/corcondor/gvqcc/tree/f56e3b316a6a5f449b84c6d1065c3c25ff4dfa78/research/invsqrt-temporal-dual-20261212)は各時点を個別に調べた。今回は、全時点をまとめて不可能な式を除外し、回転をかける時点と、条件を読む時点を別々に選んだ。回転後に測定結果が残す符号を消す費用も加えて比較する。

1. [224入力の反例](witness.json)を使うと、残り31角を固定したまま既存の線を全時点から任意に選んでXORする方式を一度に棄却できる。[積を含む反例](product_witness.bin)はもっと広い範囲を除外する。詳しくは[証明と仮定](METHODS.md)を参照。
2. 先行版の[初期角と74件の分割](seed.json)を使い、反転禁止の入力が入らないよう各組を広げた。制御SWAP 6個とCCX 10個の前後を利用する。各組の判定を構成するパリティ式は合計46本から43本に減った。
3. 全組の連立条件が含意する共通式を取り出した。4組の内側で実装する式は10、10、11、8本になる。さらに全32角を線形計画で調整した。最終的な[判定と角度](plan.json)から回路を生成できる。
4. 先に読んだ q31 と後の q31 のXORを q18 に残す。この線に4組の判定結果も加え、共通条件が成立したときだけ q31 に反映して回転する。測定による符号のうち時間差分に由来する項は、古典条件付きZとCZで消せる。[局所検算](receipts/bridge_audit.json)では全入力と追加した測定の全分岐で、制御、符号、復元の不一致は0件だった。

## 時間をまたぐ効果の切り分け

[最終角度の整数検算](receipts/time_scan.json)では、同じ判定式を前の状態に適用すると18件、後の状態だけで前の値を無視すると1,884件が許容外だった。既存ゲートの順序を部分的に入れ替えた6,250通りでは、以前の値を使うと64通りが通る。その時点の q31 で直接代用すると0通りだった。比較したのは同じ角度、同じ式での制御値で、6,250本のKMBを公式検証したという意味ではない。

一方で、共通条件が成り立つときは時点間の差を q32 だけで再現できる。この置換を実装した [folded版](receipts/folded.json)も全入力各1ショットに通過した。[符号と復元](receipts/folded_audit.json)も確認した。前の状態だけで条件を選び直しても[同じ式数とほぼ同じ余裕](receipts/early_plan.json)に到達する。今回の17 paid削減は、式の圧縮と共通条件の共有で説明できる。長い記憶が必須とは結論しない。

| 比較用KMB | 補正の期待paid | 命令数 | 全入力各1回の費用 |
|---|---:|---:|---:|
| 2時点、共通条件の取り出し前 | 81.5 | 36,741 | [63,662.58](receipts/unfactored.json) |
| 2時点、共通条件を共有 | 72.5 | 36,697 | [63,339.07](receipts/one.json) |
| 後の時点に式を変換 | 72.5 | 36,692 | [63,339.21](receipts/folded.json) |

3行目は命令を5個減らせる。精密回転数、期待paid、最小余裕は2行目と同一。回路ごとに乱数列が変わるため小さい費用差を構造的な優劣とはみなさない。64ショットを両saltで実測した新回路は2行目。

## 再現

Python 3.12、Kickmix 1.0.0、NumPy 2.3.5、SciPy 1.17.0、g++、Linux x86-64で実行した。このディレクトリから次を実行する。先頭のコマンドは標準ライブラリのみで原票とハッシュを検査する。

```bash
python checks.py
python -m pip install -r requirements.txt
bash reproduce.sh --search
```

[再現スクリプト](reproduce.sh)は同梱の回路から親を復元し、3候補を再生成して各SHAを照合する。局所分岐、固定角の反例、6,250通りの探索も検査する。`--search` は積の反例を再生成し、先行版の74件の分割から判定と角度を再探索する。数値ライブラリの差で同点解は変わりうる。単に実回路を再生成する場合は次の手順を使う。

```bash
python recover.py parent.kmb
python build.py parent.kmb plan.json new.kmb
cmp new.kmb invsqrt.kmb
python build.py parent.kmb plan.json folded.kmb folded
python build.py parent.kmb plan.json unfactored.kmb unfactored
```

[公開検証器](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py)を指定すると、[full.sh](full.sh)が検証器のSHA-256を確認して両saltで再実行する。verification内の原票が更新される。

```bash
VERIFY=/path/to/verify_submission_invsqrt.py WORKERS=4 bash full.sh
```
