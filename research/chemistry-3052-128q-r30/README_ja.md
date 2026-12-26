# Chemistry ANGLE R30: 3,052 paid / 128Q

**Kaggle未提出。** 目標3,050 paidまでは2 paid。R30で変えたのは物理係数 W と H2_I で、ANGLE回路は前版R29と同じです。

| 指標 | R30 |
|---|---:|
| ANGLE実行paid（全履歴・片道） | 3,052 |
| ANGLE最大幅 / 全体幅 | 128Q / 405Q |
| 公式費用（両saltで同値） | 237,749,931.20598203 |
| 反応深度 / HMR / 命令数 | 862 / 1,386 / 368,538 |

[検証済み提出ZIP](Chemistry_3052_128Q_R30.zip)（実KMB 15本と `submission.npz`、全16ファイル）

- ZIP SHA-256: `281e813fddf6752cdb4621346b2053830d48dd4fd0b2b2c83762925b7e95a984`
- 公式提出識別子: `c058c10fc00599976f4396ae0b768ebcad2c0ed51329c8e253a5097026435da5`
- [全測定履歴・36,570遷移](p30/candidate_exact.json)、公式 [default](p30/candidate_default.json) / [notebook-verification](p30/candidate_notebook.json) 各78,016ショット。全てPASS。再生成後の対応する `rep30_*.json` とバイト一致。
- [3,063 → 3,052の成功要因と全15 Bankの検討](public/JOINT_LIFT.md)。Bank 0は223→220、Bank 1・5・7・11は各214→212。H127の211 paid部分構成は採用回路に含めていません。
- [Bank 1](certs/1.json)・[5](certs/5.json)・[7](certs/7.json)・[11](certs/11.json)の採用構成証明書、検証コード、公開用の数学小例を同梱。過去の候補や探索キャッシュを含む研究ZIP全体の転載ではありません。

## 照合

```sh
unzip Chemistry_3052_128Q_R30.zip -d p30/candidate
(cd p30/candidate && sha256sum -c ../family30.sha256)
python3 check.py p30/candidate p30/candidate
```

上記は提出識別子と原票の照合。全履歴検証を再実行する場合は NumPy と KickMix 1.0.0 を用意して `python3 p30/exact30.py p30/candidate`。公式検証器は別途競技配布のものが必要です。係数の誤差余裕は約8.25×10⁻¹²のため数値環境を変える場合は再検証してください。

[前の公開D921（3,056 paid）](https://github.com/corcondor/gvqcc/tree/f1140e410e7ba52f7118fa565ece50c88e06efde/research/chemistry-3056-128q-d921)。
