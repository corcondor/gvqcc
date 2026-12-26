# FeMoCo ANGLE 128Q で 3,105 から 3,099.5 paid へ

2026年12月23日。Kaggle 未提出。出発点は [3,105 paid 版](https://github.com/corcondor/gvqcc/tree/04bad74bd7956bb75fe224fa5922d81bd6b71669/research/chemistry-h138-m94-20261223)。全段を含む評価上の量子ビット数は 405。ANGLE 回路の最大幅は 128Q を維持した。

**採用版は [chem_128q_3099_5.zip](chem_128q_3099_5.zip)**。ルート直下の 15 本のバイナリ KMB と submission.npz が評価対象。末尾が 9375 の ZIP は途中版。

| 検証 | 片道 paid | 公式費用 | 結果 |
|---|---:|---:|---|
| [全測定履歴](results/exact.json) | 6,199 / 2 | — | 36,570 遷移 PASS |
| [default](results/default.json) | 3,099.500083316243 | 239,553,083.37238333 | 78,016 shots PASS |
| [notebook-verification](results/notebook-verification.json) | 3,099.500224312962 | 239,553,088.72476405 | 78,016 shots PASS |

1 回の片道では 3,099 または 3,100 paid。全履歴で 3,100 未満という意味にはならない。厳密な期待値も 2 種の実測平均も 3,100 未満。費用は高い方で比較して 208,777.15 減、2.4 億までの余裕は 446,911.28。反応深度は 1,121 から 1,075 へ下がった。命令数は 871,308 から 924,768 へ増加した。

| 変更箇所 | 採用前 | 採用後 | 決め手 |
|---|---:|---:|---|
| Bank 1, 5, 7, 11 | 各 222 | 各 221 | 補完していた 4 点繊維を含め 10 本同時に解き、高位次元を 137 にした |
| Bank 0 | 233 | 231.5 | タグ 4 個を後で戻し、最後の補正を 1 個の条件付き CCZ にまとめた |
| 残り 10 Bank | 1,984 | 1,984 | 全ファイルが親と同一 |

[集計と Bank ごとの差分](results/summary.json) ・ [SHA-256 一覧](results/circuits.sha256) ・ [着想と反例](WHY_ja.md) ・ [高位基底の詳細](high/notes_ja.md) ・ [他の 10 Bank の検討](light/exceptional_bound_ja.md)

## 再生成

Python と NumPy、KickMix 1.0.0 を使う。以下の作業場所はこの README のディレクトリ。出力には新しいディレクトリ名を指定する。Python の最適化オプションは無効にする。

```bash
python -m zipfile -e chem_128q_3099_5.zip unpacked
bash replay.sh unpacked regenerated
python -B audit_branch.py regenerated
export ANGLE_PARENT="$PWD/unpacked"
python -B high/check_schedule.py
python -B bank0/check_order.py
```

変更 5 本は証明書と角度表から生成し、残る 10 本と NPZ をコピーする。入力に [親 ZIP](../chemistry-h138-m94-20261223/Chemistry_3105_128Q_verified_dfthcsos.zip) の展開先を指定してもよい。両方からの再現で全 16 ファイルのバイト一致を確認した。

積の探索も検査するには GNU make、G++、libstdc++ を用意し、次を実行する。

```bash
bash replay.sh unpacked regrown --regrow
python -B audit_branch.py regrown
```

このモードは保存した前段と繊維分割固有の 37 対を起点に、後続 274 対を再探索する。C++ の乱択順序は標準ライブラリに依存する。探索を再現しない通常モードでは C++ は不要。

## 検証環境

公式検証器、ネイティブ環境、全履歴検証器の本体はこのディレクトリに同梱していない。[検証環境のハッシュ](validation/verifier.sha256) に合う環境のルートへ validation 内の 4 ファイルを置き、次のように実行する。公式検証器のコードは変更していない。集計器では固定費用と測定に依存する費用を区別する。

```bash
bash "$RUNTIME/verify.sh" regenerated fresh_reports
```

公式は各住所 64 ショット。全履歴検査は 15 Bank × 1,219 住所 × 正逆 2 方向で、位相と作業線も含む。exact.json の delta_from_parent は検証器既定の 3,124 基準。今回の 3,105 基準の差は summary.json の delta_paid_from_3105 を使う。

- 採用 ZIP の SHA-256 は `eeb159183adcd05b9a95d31b93e64ca3ab394c201a54580143d8c84b19ee02ac`
- 評価対象の submission_sha256 は `c2db476bbfee86993169bef3378b734dfa452e29a2a592ddae1cce513439b350`
- 途中版の検証原票は [3,101](checkpoints/3101/summary.json)、[3,099.9375](checkpoints/3099_9375/summary.json)、[3,099.75](checkpoints/3099_75/summary.json) に保存。最後の二つは各ディレクトリの angle_k_0.json を bank0/cond.py に渡して再生成できる。
