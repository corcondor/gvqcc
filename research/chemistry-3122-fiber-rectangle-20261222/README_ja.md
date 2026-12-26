# Chemistry (`dfthcsos` / ANGLE 128Q) 3,124 → 3,122 paid 削減（算術繊維長方形論による Bank 4・Bank 6 の `pb: 2 → 0, zn: 1 → 2` 同時再合成）

- 対象ベースライン: `g12`（片道 `3,124 paid`, 往復 `6,248`, 総 Toffoli `12,670.0`, `405Q`, 公式費用 `240,486,488.35639358`, `lambda_eff = 46.86612457859893`）
- 本ブランチの検証済み成果: **片道 `3,122 paid`（`-2 paid`）, 往復 `6,244`, 総 Toffoli `12,666.0`, `405Q`（`max_angle_width = 128Q`）, 公式費用 `240,410,565.23457628`（`-75,923.12181730`）**
- 変更ファイル: `angle_k_4.kmb`（`202 → 201 paid`, `126Q → 124Q`, `80 → 78 HMR`）および `angle_k_6.kmb`（`202 → 201 paid`, `126Q → 124Q`, `80 → 78 HMR`）。`submission.npz` と他 13 バンクは `g12` とバイト単位で同一。

## 1. 検証結果

| 項目 | ベースライン (`g12`) | 本ブランチ (`3,122`) | 差分 |
|---|---:|---:|---:|
| 片道実行 `paid` (`angles_toffoli_per_pass`) | `3,124` | **`3,122`** | **`-2`** |
| 往復 ANGLE Toffoli (`angles_toffoli`) | `6,248` | **`6,244`** | **`-4`** |
| 総 Toffoli (`toffoli_count`) | `12,670.0` | **`12,666.0`** | **`-4.0`** |
| 全体量子ビット数 (`num_qubits`) | `405` | `405` (`angles_qubits = 128`) | `0` |
| 全体 `hmr_per_pass` | `1,456` | **`1,452`** | **`-4`** |
| `lambda_eff` | `46.86612457859893` | `46.86612457859893` | `0` |
| **公式費用 (`score`)** | `240,486,488.35639358` | **`240,410,565.23457628`** | **`-75,923.12181730`** |

- **`submission_sha256`**: `ac7c0b2db53006c532dce6ca7963e5a9651e4feeab96bfdfc7fca9644bc9c661`
- **`angle_k_4.kmb` SHA-256**: `0294453fa1ba519d077f9a287f768648f4699d319c9e326f9047e3149579abd1`
- **`angle_k_6.kmb` SHA-256**: `fc1950b70158201f641f2929078aabaedb8bb0d9421b3db155f42cc20bccd38c`
- **`submission.npz` SHA-256**: `e0390973293937355dfef94bffc265455d946eb05100fed681d4ca9d46573eca`
- **厳密全履歴検証（`Validation/exact.py`）**: `PASS`（全 15 バンク、36,570 正逆遷移、`all_histories = true`、位相・作業線復元誤差 0）。原票: `proof/exact_3122.json`。
- **公式検証器（`official_verifiers/dfthcsos/verify.py`, `--shots-per-address 64`）**:
  - `default` salt（78,016 ショット）: `PASS`, `score = 240410565.23457628`
  - `notebook-verification` salt（78,016 ショット）: `PASS`, `score = 240410565.23457628`
  - 原票: `proof/verify_dual_salt_64.log`。

## 2. 算術繊維長方形論による削減構造

1. **例外列 `cb` の商方程式と `pb: 2 → 0, zn: 1 → 2` の収支**:
   - `g12` の全 15 バンクのうち、Bank 4・6・8 のみが `ph+m1 = 44, pb(cb) = 2, zn = 1`（計 `47`、`paid = 202`）を持つ。
   - `pb` の 2 本の選択ゲートを除去し、代わりに末尾の 2 本の `zn` ゲート（`3166` 由来の 2 次元部分空間 `s_zn2`）で吸収することで、各バンク `head (-2) + tail (+1) = -1 paid`（`202 → 201`）、幅 `126Q → 124Q`、`HMR 80 → 78` を同時に達成する。
   - 列 `cb` における `mix`＋線形出力残差を `span(s_zn2)` で割った 22 次元商空間上の方程式により、`pb = 0` でも 52/76 行が一致し、残る `|bad_m| = 24` 行を覆う `cb`-差分サポート `sv ∈ B_pre`（重み `|S| = 30`）を抽出できる。
2. **ゲート数不変量と `U18` 解放＋`Q6`-トンネル誘導合成**:
   - `U18 = base17 (8) + ph1[:10]`（自由度 `n_free = 28`）から開始し、22 次元商方程式の行解空間 `X28` を 64-way OpenMP ソルバ（`solve_rows_all_omp.c`）で全列挙。
   - `U_ext`（`dim = d_ext`、`T7 = Q6 + ⟨sv⟩` を包含）と 1 本の `m1_seed`（`sv · (b0 ⊕ mx[cb])`）、残りの `graph(L_b)` ゲート群の総数は
     $$10 + (d_{\mathrm{ext}} - 18) + 1 + (52 - (d_{\mathrm{ext}} + 1)) = 44$$
     と `d_ext` に依らず不変（常に `paid = 201`）。
   - `guided_batch_omp.c`（対数生存確率による誘導探索）および `tunnel_batch_omp.c`（C ネイティブ RREF 商射影による `T7` トンネル走査）により、Bank 6 は `Lane B` で `U31`（`20 m1` ゲート）、Bank 4 は `Fast Lane A` で `U30`（`21 m1` ゲート）へ到達。
3. **77 次元全空間線形拡張 `Lb_pi` と `A_cb` 事前選別**:
   - `B_pre` 基底を 77 次元基底 `B77` に拡張した線形写像 `Lb_pi` を用いて `graph(L_b)` の双線形整合性を厳密化し、さらに `pb` 除去後の列 `cb` スパン `A_cb` が `z_masks[0], z_masks[1]` を張る（rank `76/76`）`chosen_x ∈ X_fin` を選別して実 KMB を出力。

## 3. 今後の探索ターゲット（`3,121 → 3,120` 以降）

- **Bank 8（`202 → 201`, 合計 `3,121 paid`）**: 同一構造（`pb = 2, zn = 1`）。`U17`（`n_free = 29`）の解空間キャッシュをもとに、さらなる閉包探索を継続中。
- **10 バンク共通の 3 本選択列 `sels[x_3]`（`3 → 2`, `-1 paid` / バンク）**: Bank 2, 3, 4, 6, 8, 9, 10, 12, 13, 14 のすべてで 3 本の `x_3` 選択ゲートに 64/76 行で定数となる線形ビット（`|bad| = 12`、最小被覆 `min_w(B_pre) = 18`）が存在することを発見。`ph + m1` の `x_3`-差分再合成により、既存 `Research/Mixed` の固定頭部障壁を超える新経路を検証中。

## 4. 収録ファイル

- `kmb/angle_k_4.kmb`, `kmb/angle_k_6.kmb` — 検証済み `201 paid` 実 KMB
- `proof/exact_3122.json` — `Validation/exact.py` 全 15 バンク・36,570 遷移 PASS 原票
- `proof/verify_dual_salt_64.log` — 公式検証器 `default` / `notebook-verification` 両 salt 各 64 ショット PASS ログ
- `solvers/` — Python ソルバ（`solve_201_u18.py` 等）および C/OpenMP 実装
