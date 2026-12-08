# DQI 889Q(QV2 生成器)の改造記録 — 2026-12-08

公開の QV2 生成器キット(Matt Liston)にソース差分を当てて組み立て直し、**変更していない公式検証器**(102,400 ショット)で確認した記録。何も提出していない。

## 検証済みの値

| 版 | 実行 Toffoli(平均) | 静的 | 値/位相の誤り | 回路 SHA-256 先頭 |
|---|---:|---:|---|---|
| キットそのまま | 約 333,238 | 333,684 | — | 3c03fa53 |
| n9(ノード 7,8 を整列しない) | 333,160.0 | 333,606 | 0 / 0(3 salt) | 15f04b34 |
| n9 + fc2(末尾セルの割り算を共有) | 333,087.8 | 333,534 | 位相 0。値の誤り 1 件(1 salt)— 同じ入力で n9 にも出る | ddedffeb |
| **all1**(n9 + fc2 + `--free-norm-pay` + fanout) | **333,082.9** | 333,524 | **0 / 0(3 salt)** | 7ba45a85 |

原票は `result_*.json`。値の誤りが元の版に由来することは `result_n9_same_inputs.json`(公式検証器の `seed` 指定で、他の版が誤った入力を n9 に流した対照)で確認した。

**スコアにはまだ効かない。** 900Q の 315,845 回路との損益分岐は 889Q で実行 323,698。

## 効かなかったもの

- fc の 1 回目: 位相誤り約 50%。`held_scalar_handoffs.py` は 3 つのマスクを「逆元の呼び出し 76/93/110 回目」で払うため、呼び出しを減らすと払い先がずれる(組立時の検査は atexit なので回路は出来てしまう)。削った位置で番号だけ数える `phantom_inverse` で修正した版が fc2。
- `--cut` 13/14/16、`--jet-prefix 15`(値の誤りも出る)、fanout 単体(後段の保持パスが同じ分を取る)、乗算テンソルの flip-graph 探索(階数は下がらず)。

## まだ回路で確かめていないもの

- `sink.py` / `sink2.py`: 補助量子ビットも Toffoli も足さず、重複する CCX/CCZ を CNOT/CZ に置き換えるパス。積 x·y を作る Toffoli `CCX x y u` の前後に `CX u t` を置くと t に x·y がちょうど足される(位相なら `CZ w u`)。条件付きのゲートは、必ず実行される側へだけ移す。ランダム小回路の差分試験(全入力で値と位相が一致)は通過。実回路では未検証。
- `extractor_cuts.py`: 抽出器と終端の 4 カット A–D(設計上 −480)と、拠点 13/15/16 の移動 E(−180)。代数は単体モデルで確認、組立と公式検証は未実施。

## 再現

`mkmod.py <作業フォルダ> <ラベル> patch_<ラベル>.py` で非公開・インターネットなしの Kaggle スクリプトを生成する(このフォルダの中身を `<作業フォルダ>/p889/` に、`kg_common.py` を `<作業フォルダ>/sr/kern/` に置き、利用者名を `<作業フォルダ>/sr/user.txt` に書く)。テストは `python test_fanout.py`、`python test_sink.py`、`python test_sink2.py 2000`。

## 由来と謝辞

原作の構築者は Syed Asad Ali。以後の改良に Atakan Aldemir、Team ThemBones、Tony Li、konrad、Matt Liston(QV2 生成器キット)、Ertugrul Ozer、Balram Srinivasan のチーム(ノルム保存の閉じ)、areebbb(保持パス、Apache-2.0)ほかの各氏。

🤖 Generated with [Claude Code](https://claude.com/claude-code)
