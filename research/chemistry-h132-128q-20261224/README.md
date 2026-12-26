# Chemistry (`dfthcsos` / ANGLE) `3,074.875 paid @ 128Q` (`H132 = 216 paid` × 4 Banks)

現行ベースライン (`3,078.875 paid @ 128Q`, commit `5490928`) から、Bank `1, 5, 7, 11` の全 4 本を高位次元 `dimH = 133 → 132` (`217 → 216 paid`) に同時縮約し、**期待実行 paid `3,074.875` (`24,599/8`)・ANGLE 最大幅 `128Q`・公式費用 `238,618,312.71`** を達成しました。

全 36,570 遷移・全測定履歴 (`Validation/exact.py`)、公式両 salt 各 64 ショット（合計 156,032 ショット）、および `angle_k_{1,5,7,11}_replay.json` からの決定論的再生成 SHA-256 一致まで確認済みです。

## 1. スコア比較

| 指標 | ベースライン (`5490928`) | 今回 (`H132` × 4 Bank) | 差分 |
|---|---:|---:|---:|
| 実行 paid（厳密期待値） | `3,078.875` (`24,631/8`) | **`3,074.875`** (`24,599/8`) | **`-4.0000`** |
| 実行 paid（測定分岐別） | `3,078` (1/8), `3,079` (7/8) | **`3,074` (1/8), `3,075` (7/8)** | **`-4`** |
| ANGLE 最大幅 / 全体幅 | `128Q` / `405Q` | **`128Q` / `405Q`** | `0` |
| 公式費用 (`default`, 64 shots) | `238,770,117.42` | **`238,618,312.71`** | **`-151,804.71`** |
| 公式費用 (`notebook-verification`, 64 shots) | `238,770,138.10` | **`238,618,263.33`** | **`-151,874.77`** |
| 公式費用（高い方） | `238,770,138.10` | **`238,618,312.71`** | **`-151,825.39`** |
| HMR / pass | `1,412` | **`1,408`** | `-4` |
| 命令数 (`num_ops`) | `659,470` | **`638,033`** | `-21,437` |
| 反応深度 (`reaction_depth`) | `1,094` | `1,109` | `+15` |
| Submission SHA-256 | `44aef1c08f449366...` | `02087ed75cab8a68...` | — |

### 変更した 4 Bank の内訳

| Bank | 変更前 | 今回 | `dimH` | `T` / `T0` / `m0` | `width` | `hmr` | `ops` | `depth` | SHA-256 |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| 1 | `217` | **`216`** | `132` | `92 / 89 / 34+1` | `128Q` | `122` | `78,556` | `99` | `4817f1d4ee51b2746d6a8ff589021caa32511c19355b16b5c97fd86b6f60b05f` |
| 5 | `217` | **`216`** | `132` | `92 / 89 / 34+1` | `128Q` | `122` | `73,960` | `102` | `ce55ecb10eeda1ef7757b12bf0ca3fef0845e043feeaf54f3e4cc92b66b2d24c` |
| 7 | `217` | **`216`** | `132` | `92 / 89 / 34+1` | `128Q` | `122` | `73,840` | `99` | `8ecc13e01b2edb220abd5e1e15b102721941e0f22a92b28dcb483d2d7ccef05d` |
| 11 | `217` | **`216`** | `132` | `92 / 89 / 34+1` | `128Q` | `122` | `78,597` | `97` | `d76d0991d53f67a287fea8201cdde3f06eea5a1fa77c4de5be49886746e3f1b0` |

## 2. 今回の技術的突破口

### (1) `H132` の厳密な 128Q 幅不変量と一意最適パラメータ
Bank `1, 5, 7, 11` (`low_defer = []`, `cap = 99`, `cut = 54`) では、中間領域 (`pos = m0..53`) の保持本数は

$$\mathrm{after\_mid} = T - \mathrm{dimH} + 206 - n_f \le 97 \quad (\mathrm{peak\_mid} = \mathrm{after\_mid}+2 \le 99 = 128\mathrm{Q})$$

を満たす必要があります（$n_f = 2 m_0 + \mathrm{part}$）。
`dimH = 132` では全 132 本の高位ベクトルが `pos = 54` までに生成されるため、`MIN_M0 = 33+1` ($n_f = 67$) や `T = 91` では `after_mid = 98 → peak = 100` で幅超過します。
一方 **$n_f \ge T - 23$ の等号条件**から、**`T = 92, T0 = 89, MIN_M0 = 34+1` ($n_f = 69$)** が 128Q 制約下での一意最適点となります。

$$\mathrm{paid} = (132 - 14) + 4 + 94 = \mathbf{216\ \mathrm{paid}}$$

### (2) 全 94 ゲート先行 Domino 初期化 + 5-Link 構造 (`len(U) = 64, dim(Y) = 32`)
1. `Q(fix14) ∩ H` 内の 2 本の Domino リンク $(v_0, v_1)$ を先に全 94 ゲート上で探索し、被覆サイズ $|t_{01}| = 28\text{--}29$（追加幅 $\le 12$）の対を選択してから `first_34+1` を残余ゲートから選びます（`len(U_ch) = 19, rk = 88, u_at_89 = 21, m = 41`）。
2. `boot_avx2` の多重カバレッジ探索により `(U_60, T0 = 89)` を生成した後、外側に 3 リンクを追加して **計 5 リンク**（`len(U) = 64, rk(S) = 67, dim(Y) = 32`）とし、`twins_p1` で `+2` ブーストして **`L_H = 69/92`** を達成します。
3. 末尾 128/128 閉包 (`retail`) では、3 次式である `p1_nr` を `C_avail` / `fix17_bg` から除外する修正により、6 本目リンク探索が全 4 Bank で初回〜数回以内に 128/128 通過するようになりました。

### (3) 全 `(a, b) ∈ span(J)` Stage 3A 合成 (`gen_all_ab`) と `tight.c` の拡張
`H132` では `free = 135`, `r = -7` と `H133` より制約がきつく、従来の `joint.c` (`wcap = 37`) と `b = J[1]` 固定探索では `70/92` や `71/92` で停止していました。
- **`tight.c` の拡張**: `wcap = min(43, db + 24)`, `cap = 33`, `cap2 = 78 - nc`, `rounds = 3, tries = 90` (`np <= 74`)。
- **`gen_all_ab`**: `span(J)` 内の全ペア $(a, b)$ を列挙し、支持サイズ最小順かつ `r`-スコア順に並列探索。
- **69→70 の低パッチ選別 + 自動リブースティング + 1 ステップ・バックトラック**: `len(U) = 69` で `patch <= 10` に絞ることで `70/92` の `kb` を `37 → 41..42` に押し上げ、全 4 Bank で `69 → 92` を安定完走させました。

## 3. 検証結果

| 検証項目 | 結果 | 原票 |
|---|---|---|
| `Validation/exact.py` (全 36,570 遷移・全測定履歴) | **PASS** (`3,074.875 paid`, `max_angle_width = 128`) | `results/exact.json` |
| 公式 `dfthcsos/verify.py --shots-per-address 64` (`default`) | **PASS** (`78,016 shots`, `238,618,312.71`) | `results/official_default_64.txt` |
| 公式 `dfthcsos/verify.py --shots-per-address 64 --salt notebook-verification` | **PASS** (`78,016 shots`, `238,618,263.33`) | `results/official_nbv_64.txt` |
| `angle_k_{1,5,7,11}_replay.json` からの決定論的再生成 SHA-256 一致 | **PASS (4/4 Bank)** | `solver/certs/` |

## 4. 収録ファイル

- `results/Chemistry_3074p875_128Q_verified.zip`: 検証済み提出パッケージ（全 16 ファイル、Submission SHA-256 `02087ed75cab8a681ebad4cd750390a2e41eafb41fc1416f7db0b19a354d90cd`）
- `results/circuits.sha256`: 全 16 ファイルの SHA-256 一覧
- `results/exact.json`, `results/official_default_64.txt`, `results/official_nbv_64.txt`: 検証原票
- `solver/solve_h132_216.py`: 全 4 Bank 共通の `H132 = 216 paid @ 128Q` マスターソルバー
- `solver/tight.c`: C99 + BMI2 Stage 3A 合成器（`wcap = 43` 拡張版）
- `solver/emit_h132.py`, `solver/fast_factor_h132.py`: `control_cube = 3` 対応エミッタ
- `solver/certs/angle_k_{1,5,7,11}_{final,replay}.json`: 全 4 Bank の再現証明書
