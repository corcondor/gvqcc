# Chemistry (`dfthcsos` / ANGLE) `3,068.75 paid @ 128Q` (`H131 = 215 paid` × 4 Banks + Bank 0 `224.75 paid`)

現行 PR #701 (`3,074.875 paid @ 128Q`, commit `953b2bd`, 公式費用 `238,618,312.71`) から、**5 Bank 同時縮約**（Bank `1, 5, 7, 11` を `H132 → H131` の `216 → 215 paid`、さらに Bank `0` を `H133 → H131` + `d_tail = 1` 従属尾配置 + `p2` 測定位相圧縮により `226.875 → 224.750 paid`）を達成し、**期待実行 paid `3,068.75` (`12,275/4`)・ANGLE 最大幅 `128Q`・公式費用 `238,385,798.73`**（目標の `3,069 paid` 未満を突破）に到達しました。

全 36,570 遷移・全測定履歴 (`Validation/exact.py`)、公式両 salt 各 64 ショット（合計 156,032 ショット）、および 5 Bank すべての `angle_k_{0,1,5,7,11}_replay.json` からの決定論的再生成 SHA-256 完全一致を確認済みです。

## 1. スコア比較

| 指標 | 基準 (`5490928`) | PR #701 (`953b2bd`) | 今回 (`H131` × 5 Bank) | PR #701 比 |
|---|---:|---:|---:|---:|
| 実行 paid（厳密期待値） | `3,078.875` (`24,631/8`) | `3,074.875` (`24,599/8`) | **`3,068.75`** (`12,275/4`) | **`-6.125`** |
| 実行 paid（測定分岐別） | `3,078` (1/8), `3,079` (7/8) | `3,074` (1/8), `3,075` (7/8) | **`3,068` (1/4), `3,069` (3/4)** | **`-6`** |
| ANGLE 最大幅 / 全体幅 | `128Q` / `405Q` | `128Q` / `405Q` | **`128Q` / `405Q`** | `0` |
| 公式費用 (`default`, 64 shots) | `238,770,117.42` | `238,618,312.71` | **`238,385,730.12`** | **`-232,582.59`** |
| 公式費用 (`notebook-verification`, 64 shots) | `238,770,138.10` | `238,618,263.33` | **`238,385,798.73`** | **`-232,464.60`** |
| 公式費用（高い方） | `238,770,138.10` | `238,618,312.71` | **`238,385,798.73`** | **`-232,513.98`** |
| 総 Toffoli 期待値 (`default` / `nbv`) | `12,579.75` | `12,571.75` | **`12,559.50`** (`12559.497` / `12559.501`) | **`-12.25`** |
| HMR / pass | `1,412` | `1,408` | **`1,402`** | `-6` |
| 命令数 (`num_ops`) | `659,470` | `638,033` | **`643,142`** | `+5,109` |
| 反応深度 (`reaction_depth`) | `1,094` | `1,109` | **`1,103`** | `-6` |
| Submission SHA-256 | `44aef1c08f449366...` | `02087ed75cab8a68...` | **`4f6d3d49d5777efadc...`** | — |

### 変更した 5 Bank の内訳

| Bank | PR #701 | 今回 | `dimH` | 構成 | `width` | `hmr` | `ops` | `depth` | SHA-256 |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| 0 | `226.875` | **`224.75`** (`899/4`) | `131` | `r=4`, `d_tail=1`, `p2` 位相 (`flags=[2,3]`) | `128Q` | `130` | `80,664` | `105` | `79fb71d16a788cf468aa7c869556536be9176d1534dac4119306650140e72652` |
| 1 | `216` | **`215`** | `131` | `T=91, T0=88, m0=34+1`, `zero-out` | `128Q` | `121` | `74,292` | `104` | `a31d077f3f3e896bb4a36ab8765238fe52d044769318b047f25835fc0cc28a62` |
| 5 | `216` | **`215`** | `131` | `T=91, T0=88, m0=34+1`, `zero-out` | `128Q` | `121` | `74,432` | `98` | `345f888e5664af72dfb3651e4472e92661fabaa998f558aaf232ce3b892f83c7` |
| 7 | `216` | **`215`** | `131` | `T=91, T0=88, m0=34+1`, `DEP-FG` | `128Q` | `121` | `78,517` | `92` | `edbb005f0cf4190639f51b2eacefc665541473fb53e8a3f05faf77098829cb1e` |
| 11 | `216` | **`215`** | `131` | `T=91, T0=88, m0=34+1`, `zero-out` | `128Q` | `121` | `72,475` | `100` | `4759a4b99f30736d3d8fb41fb23a635ef0fea9bb4f5fe8cca4ced5455e11388d` |

## 2. 今回の 5 つの技術的突破口

### (1) Bank `1, 5, 7, 11` の `H131 = 215 paid @ 128Q` 同時達成
`dimH = 131` では `T = 91, T0 = 88, MIN_M0 = 34+1` ($n_f = 69$) において $(131 - 14) + 4 + 94 = 215\ \mathrm{paid}$ が成立します。
- **`p1` 非干渉 160 行 `cover.exe` 吸収 (`solve_h131_215_zeroOut.py`)**: 外部リンク (`links_out`) を 0 本にし、全 Domino リンクを `U_66` 内に直接吸収することで `|K| = 69, |R| = 69, |J| = 2, L_H = 71/91` を維持し、Stage 3A を `H132` より約 8 倍容易にしました（Bank `1, 5, 11` を完走）。
- **`DEP-FG` (`solve_h131_depfg.py`)**: Bank `7` は `v0, v1, v2` の被覆条件が厳しく `u_at_88 = 19` で停滞していましたが、`first_34+1` 側に `DROP = 1` の線形従属を明示構成して `rk = 86 → u_at_88 = 21` に引き上げ、`215 paid @ 128Q` を突破しました。

### (2) Bank `0` (`H131`) の厳密 128Q ストリーム幅プラトー定理
Bank `0` (`dimH = 131, dim(G) = 138, cap = 94`) の中間ゲート領域 (`ik = MIN_M0 .. cut - 1`) における保持線数 $LG_{\mathrm{plateau}}$ を厳密に導出したところ、復元タグ数 $n_{\mathrm{restore}}$ が完全に相殺され、次の一意な必要十分条件が成立することを証明しました：

$$LG_{\mathrm{plateau}} = 161 - 2\cdot\mathrm{MIN\_M0} - n_{\mathrm{partial}} - d_{\mathrm{tail}} + n_{\mathrm{protect}} \le 92 \iff \boxed{2\cdot\mathrm{MIN\_M0} + n_{\mathrm{partial}} + d_{\mathrm{tail}} - n_{\mathrm{protect}} \ge 69}$$

ここで $d_{\mathrm{tail}}$ は末尾 38 ゲートの制御空間と $F_{1219} + \mathrm{protect}$ の間の線形従属次元です。この定理により、`MIN_M0 = 33, partial = 1` が幅 95 で落ちた原因、および `MIN_M0 = 34, partial = 1, protect = [p2]` で $r = 4$ に落とすには **$d_{\mathrm{tail}} \ge 1$ が必要十分**であることが 1 本の誤差もなく確定しました。

### (3) `d_tail = 1` 従属尾配置 + 全 9 鎖の無コスト収容 (`solve_b0_h131_dtail1.py`)
138 次元空間 $G / (F_{1219} + [p_2])$ における 94 ゲート制御（188 本）の 68 次元核空間から、ゲート重み 30 の線形従属集合 $D_{\mathrm{gs}}$ ($|D_{\mathrm{gs}}| = 30$) を抽出しました。
- $D_{\mathrm{gs}}$ を種として 35 ゲート内に `v0` (`solve2_q13` ランク 2 表現, `len(U_ch) = 15`) と `v1_res, v2_res` (`+0` ゲート) を収容。
- 残余 59 ゲートから `DROP = 1` の `F_34 + partial(1)` を構成し `rk(U_ch + F_34 + partial + [v1_res, v2_res]) = 85` (`u_at_88 = 21 @ m = 40`) を達成。
- この初期化により、ランダムな $T_0$ の約 20% で `v3` (`<= +3` ゲート) および `v4..v8` (`+0` ゲート) の **全 9 鎖が 38 ゲート尾 (`d_tail = 1`) 内に収容**され、STEP 2〜5 が 95.7 秒で完走、`verify_stream_peak` が全 94 ゲート `peak_G = 94 (128Q)`・`end_mid = 89`・`cut_tot = 93` で完全通過しました。

### (4) Bank `0` 末尾の `p2` 位相圧縮 (`0.875 → 0.750 paid`, `-0.125 paid`)
`protect = [p2_1219]` を末尾空間 `Lt` (`len = 93`) に含めることで、`terminal7.py` の 2 次閉包が `start = 91/93`・`flags = [2, 3]` に収縮します。これにより従来の 3 フラグ補正 (`7/8 = 0.875 paid`) を 2 フラグ補正 (`3/4 = 0.750 paid`) へ圧縮し、追加の量子幅や復元コストなしで **`-0.125 paid`** を削減しました。Bank `0` の期待 paid は

$$\mathrm{paid}_{\mathrm{Bank\,0}} = (131 - 14) + 9 + 94 + 4 + \frac{3}{4} = 224 + 0.75 = \mathbf{224.75\ \mathrm{paid}}$$

となり、測定分岐別でも `224 paid` (確率 1/4) / `225 paid` (確率 3/4) に収まります。

### (5) Stern-ISD 高速化器 (`cover_isd.c`)
Stage 3A 終盤・Stage 3B ストリーム合成・Bank `0` 末尾位相回復 (`recover_b0.py`) の低重み符号語探索を C99 + OpenMP の Stern-ISD (`cover_isd.c`) に置き換え、従来数分かかっていた各ステップを `0.04s〜0.20s`（約 1,000 倍高速化）に短縮しました。

## 3. 検証結果

| 検証項目 | 結果 | 原票 |
|---|---|---|
| `Validation/exact.py` (全 36,570 遷移・全測定履歴) | **PASS** (`3,068.75 paid`, `max_angle_width = 128`) | `results/exact.json` |
| 公式 `dfthcsos/verify.py --shots-per-address 64` (`default`) | **PASS** (`78,016 shots`, `238,385,730.12`) | `results/official_default_64.txt` |
| 公式 `dfthcsos/verify.py --shots-per-address 64 --salt notebook-verification` | **PASS** (`78,016 shots`, `238,385,798.73`) | `results/official_nbv_64.txt` |
| `angle_k_{0,1,5,7,11}_replay.json` からの決定論的再生成 SHA-256 一致 | **PASS (5/5 Bank)** | `solver/certs/` |

## 4. 収録ファイル

- `results/Chemistry_3068p750_128Q_verified.zip`: 検証済み提出パッケージ（全 16 ファイル、Submission SHA-256 `4f6d3d49d5777efadc7d6b17a86bacde92af0297e924822f7ba1e74b85a89ae9`）
- `results/circuits.sha256`: 全 16 ファイルの SHA-256 一覧
- `results/exact.json`, `results/official_default_64.txt`, `results/official_nbv_64.txt`: 厳密検証および公式両 salt 64-shot 検証原票
- `solver/solve_b0_h131_dtail1.py`: Bank `0` (`H131`, `r=4`, `d_tail=1`, `224.75 paid @ 128Q`) マスターソルバー
- `solver/solve_h131_215_zeroOut.py`, `solver/solve_h131_depfg.py`: Bank `1, 5, 7, 11` (`H131 = 215 paid @ 128Q`) ソルバー
- `solver/cover_isd.c`, `solver/tight_h131.c`, `solver/boot_avx2.c`, `solver/twins_p1.c`: C99 + AVX2/BMI2/OpenMP 高速化器
- `solver/terminal7.py`, `solver/recover_b0.py`, `solver/emit_b0_h131.py`, `solver/emit_h131.py`, `solver/factor.py`: 1D/2D/3D 末尾位相消去および KMB エミッタ
- `solver/certs/angle_k_{0,1,5,7,11}_{final,replay}.json`, `angle_k_0_{hits,init}.json`: 全 5 Bank の決定論的再現証明書

## 5. 次の削減余地

1. **Bank `0` の 1D 位相圧縮 (`flags = [3]`, `0.500 paid`, さらに `-0.250 paid` → `3,068.50 paid`)**: `terminal7.py` / `recover_b0.py` はすでに `flags = [3]` に対応しており、`p2 + p3` 同時保護の数学的閉包も確認済みです。幅定理より $2\cdot\mathrm{MIN\_M0} + n_{\mathrm{partial}} + d_{\mathrm{tail}} \ge 71$（例: `MIN_M0 = 35, d_tail = 1` または `MIN_M0 = 34, partial = 1, d_tail = 2`）を満たす初期化を構成すれば `224.50 paid @ 128Q` が狙えます。
2. **高位次元 `H130` 探索および残り 10 Bank の同時再設計**: 今回の 5 Bank すべてで `dimH = 131` に到達したため、次の大きな段差は `H130` の 128Q 成立条件と残り 10 Bank の選択ゲート削減です。
