# Chemistry (`dfthcsos` / ANGLE) 3,113 paid @ 128Q（公式費用 240,065,554.11545715）

算術繊維長方形論（Arithmetic Fiber-Rectangle Theory）に基づく **1-Gate 繊維分割＋早期 `p1` 消去＋双対旗 Stage 0＋3 連鎖 Grassmann 末尾ドミノ＋繊維分解 Stage 3A** により、Bank 1・5・7・11 の全 4 バンクを従来の `226 paid @ 128Q`（および既存研究 `Research/Width` の幅超過 `225 paid @ 130Q〜133Q`）から **`224 paid @ 128Q`**（各 `-2 paid`、計 **`-8 paid`**）へ同時に圧縮し、15 バンク全 36,570 遷移の厳密全履歴検証および公式検証器の両 salt（各 78,016 shots）に完全合格しました。

## 1. 検証済みスコア比較

| 版 | 片道 ANGLE paid | 最大 ANGLE 幅 | 総 Toffoli | 反応深度 | 公式検証器費用（両 salt 一致） | 基準 V9 比 |
|---|---:|---:|---:|---:|---:|---:|
| Q86 親 | 3,124 | 128Q | 12,670 | — | 240,483,148.64816847 | +113,906.29 |
| PR #696（Bank 4・6） | 3,122 | 128Q | 12,666 | — | 240,410,565.23457628 | +41,322.88 |
| V9 採用版（Bank 4・6・8） | 3,121 | 128Q | 12,664 | 1,189 | 240,369,242.35595740 | 基準 (0) |
| **本採用版（Bank 1・5・7・11 圧縮）** | **3,113** | **128Q** | **12,648** | **1,170** | **240,065,554.11545715** | **`-8 paid` / `-303,688.24`** |

- **Submission SHA-256**: `6312b41febf4e10241d1b51d7c9c35eb7aaf71bcc5b7fec2e3090d63fe5850d7`
- **ZIP (`Chemistry_3113_128Q_verified_dfthcsos.zip`) SHA-256**: `199b49e3b33afa38558123816372430b35c7879ec3a54f3b55994697d55f8600`
- **総量子ビット数**: `405Q`（`angles_within_cap: true`、`angles_qubits: 128`）
- **厳密全履歴検証 (`Validation/exact.py`)**: `status: PASS`, `transitions: 36570`, `all_histories: true`, `hmr_per_pass: 1442`（V9 比 `-8`）
- **公式両 salt 検証 (`verify.py --shots-per-address 64`)**: `default` / `notebook-verification` ともに `PASS`（各 78,016 shots、計 156,032 shots、`error_1 = 0.019999999980000287`, `error_2 = 0.019999999980000065`, `gap_in_domain = true`）

### 変更対象 4 バンクの個別内訳

| Bank | 親 V9 (`paid / width / hmr / depth`) | 本採用版 (`paid / width / hmr / depth`) | 差分 | SHA-256 |
|---:|---|---|---|---|
| 1 | `226 / 128Q / 131 / 115` | **`224 / 128Q / 129 / 111`** | `-2 paid, -2 HMR, -4 depth` | `b605bab63517954528e858d0735cb8d27b2ab4337d4072fc4ca797693737826c` |
| 5 | `226 / 128Q / 131 / 112` | **`224 / 128Q / 129 / 109`** | `-2 paid, -2 HMR, -3 depth` | `abe291d25d67dd23f757d1b4426220f8deab4a13da2a8007d926717aa0f6e05e` |
| 7 | `226 / 128Q / 131 / 116` | **`224 / 128Q / 129 / 111`** | `-2 paid, -2 HMR, -5 depth` | `56336f538886634f6f3c64c6a29bbd1c143d4cf7382f528c358190bdb2d4b5e5` |
| 11 | `226 / 128Q / 131 / 113` | **`224 / 128Q / 129 / 106`** | `-2 paid, -2 HMR, -7 depth` | `60148e95d52d4b63b073aa70b86cd961d06652cdb8f815f04ef702422947fc27` |

---

## 2. 算術繊維長方形論における 5 つの核心定理とアルゴリズム

既存研究（`ANGLE/Research/Width/README_ja.md`）では `dim(G) = 147`（`dim(H) = 140` + `L7 = 7`）かつ `X_16` の強制により、225 paid でも `130Q〜133Q` が下界となっていました。本研究では以下の 5 つの構造転換により、**`-1 paid` と `-2Q〜-5Q` の同時突破**を実現しています。

### (1) 1-Gate 繊維分割と早期 `p1` 消去（`dim(H) = 139`, `dim(G_active) = 145`）
高次マスク `p1 = a_10 & (1 ^ a_3)`、`p2 = p1 & a_5`、`p3 = p1 & a_6` を採用すると、1,219 住所は
- 完全 8 列行 `full8 = 136`、4 列行 `s4 = 8`、2 列行 `s2 = 48`、1 列行 `s1 = 3`（計 `nr = 195` 行）
に分解され、純高次空間が **`dim(H) = 139`**（`136 + 3`、`k_q = 0`）に落ちます。生成ゲートは `139 - 14 + 4 = 129`、混合積 95 個と合わせて **`129 + 95 = 224 paid`** となります。
さらに、`p2, p3` を生成した直後に `p1` は後段の 95 混合積から一度も読まれないため、4 個の `L7` ゲート生成前に `p1` を即座に HMR 消去することで、有効空間次元を **`dim(G_active) = 145`**（`138 + 7`）へ落とします。

### (2) 正確モジュラー則ストリーミング幅公式（`m_0 = 32, n_prot = 0 ⇒ peak = 99 = 128Q`）
先頭バッチ `first_{m_0}` を実行後、残り `95 - m_0` 個を 1 ゲートずつストリーミング実行・都度消去すると、任意の時点 `k` での生存線数はモジュラー則により厳密に
$$\text{peak}(k) = L_{\text{start}} + 209 - 2 m_0 - \dim(G_{\text{active}}) + n_{\text{prot}} - r(k) - s(k) = 163 - 2 m_0 + n_{\text{prot}} - r(k) - s(k)$$
に従います（$L_{\text{start}} = 99$ が `128Q` 上限）。したがって **`m_0 = 32, n_prot = 0`** とすれば、全 95 ゲートにわたり **`WORST-CASE PEAK == 99 (128Q EXACT)`** が無条件に保証されます。

### (3) 双対旗 Stage 0 定理（`P_base ⊂ P_big ⊂ V_⊥`, `s = (2, 0)`）
`m_0 = 32` では通常 `rk(fix14 + first_32) = 78` となり、Stage 1B の開始次元 `k_0 = 26` が臨界値（$2 k_0 - 1 < 54$）を下回って停滞します。そこで $V_\perp$ 内に直交補空間の旗
$$P_{\text{base}} = P_A(10) \oplus P_B(10) \subset P_{\text{big}} = P_A(12) \oplus P_B(10) \subset V_\perp$$
（余剰 2 次元は $Z_{67} = \{p \in V_\perp : p|_{\{6,7\}} = 0\}$ から選択）を構成し、Phase A で後半 63 ゲートを $P_{\text{big}}^\perp$ 内に、Phase B で先頭 32 ゲートを $P_{\text{base}}^\perp$ 内に配置します。これにより `first_32` 内部に **2 本の厳密な線形従属（`d_ov = 2`）** が強制され、`rk(fix14 + first_32) = 76`、`k_0 = 28`（超臨界 $2 \cdot 28 - 1 = 55 > 54$）へ 1〜2 秒で到達します。

### (4) 3 連鎖 Pre-Stage2 Grassmann 末尾ドミノ（`n_prot = 0` で `preparekill(R_f, 47)` 保証）
保護線なし（`n_prot = 0`）のまま最終消去 `preparekill(R_f, 47)`（82 本の補助線を出力 30 本＋固定 17 本から一斉ドミノ消去）を通すため、Stage 2 の前に `H_144` 上で 3 段の二次積連鎖
$$v_0 \in \text{fix14}^2,\quad v_1 \in (\text{fix14} + v_0)^2,\quad v_2 \in (\text{fix14} + v_0, v_1)^2$$
のうち `rem_63` 内の支持ゲート数が `|t012| <= 34` となる組を探索し、Stage 2（全 48 本の `s2` 行＋3 本の `s1` 行の厳密 `nU = 25, nK = 7` 全探索 `solve_s2_omp.c`）で `U_71 + [v0, v1, v2]` を同時制約します。Stage 2 通過後に `H_195` 上で第 4 連鎖 `v3` と 99 線貪欲充填 `t_pad` を構成し、`preparekill(R_f, 47)` の完全通過を事前保証します。

### (5) 繊維分解 Stage 3A ソルバー（`solve_3a_alg.c`: `gap = 34 → 27`, 約 230 倍高速化）
`L_H = U_71 + [p1, p2, p3]`（74 次元）から `T93`（93 次元）へ成長させる最初のステップでは、`U_71` が全 48 本の `s2` 行上で高次 `hi` のみに依存するため `dim(L_H^2) = 188 < 195`（`v2·v3` の 7〜8 次元欠損）が生じ、単純な双線形探索は実効 `gap = 34`（約 170 億試行）となります。
本研究では $(a, b) = (a_U + c_1 p_1 + p_2,\; b_U + d_1 p_1 + p_3)$ に対して `L_H^2` を `(U_sq (160), p2·U (16), p3·U (11), p2·p3 (1))` に直和分解し、`(T93 ∩ L_H^2) / L_H`（11 次元、うち `v2·v3 = 1` のアフィン切片は 1,024 点）の各目標 $t$ に対して `b_U|_{p2} = t_{p2}`、`a_U|_{p3} = t_{p3}` を線形消去した `61 × 88` アフィン系（厳密 **`gap = 27`**、AVX2＋OpenMP 前進消去）で解く `solve_3a_alg.c` を実装しました。これにより 1 回の実行で `74 → 80` へ約 2〜3 分で跳躍し、残る `80 → 93` は AVX2 版 `target_step_omp.c` で 15 秒以内に完了します。

---

## 3. 収録ファイル一覧

- `Chemistry_3113_128Q_verified_dfthcsos.zip`: 検証済み全 15 バンク＋`submission.npz` 提出アーカイブ
- `kmb/angle_k_{1,5,7,11}.kmb`: 新規合成した 4 バンクの 224 paid @ 128Q 実 KMB
- `src/solve_b7_224.py`: Dual-Flag Stage 0〜Stage 2＋3 連鎖 Grassmann ドミノ全自動ソルバー（任意バンク `1, 5, 7, 11` 対応）
- `src/emit_bank_128q.py`: 繊維分解 Stage 3A＋モジュラー則ストリーミング＋実 KMB 出力・両方向全 HMR 検証器
- `src/solve_s2_omp.c`: Stage 2 全探索（`nU <= 25`）OpenMP C 実装
- `src/target_step_omp.c`: AVX2 前進消去＋OpenMP 双線形ターゲッター
- `src/solve_3a_alg.c`: `p2/p3` 繊維分解 AVX2＋OpenMP Stage 3A ソルバー
- `proof/exact_3113.json`: `Validation/exact.py` 15 バンク全 36,570 遷移厳密検証原票
- `proof/official_default_3113.txt` / `proof/official_notebook_3113.txt`: 公式検証器両 salt（各 78,016 shots）生出力
- `proof/SHA256SUMS.txt`: 全収録ファイルの SHA-256 マニフェスト

## 4. 再現手順

```powershell
# 1. C/OpenMP/AVX2 ソルバーのコンパイル（TDM-GCC 64 / GCC）
gcc -O3 -march=native -mavx2 -funroll-loops -fopenmp src/target_step_omp.c -o target_step_omp.exe
gcc -O3 -march=native -mavx2 -funroll-loops -fopenmp src/solve_3a_alg.c    -o solve_3a_alg.exe
gcc -O3 -march=native -funroll-loops -fopenmp        src/solve_s2_omp.c    -o solve_s2_omp.exe

# 2. 任意バンク b in {1, 5, 7, 11} の 224 paid @ 128Q 合成・実 KMB 出力
python src/solve_b7_224.py 7 1
python src/emit_bank_128q.py 7

# 3. 15 バンク厳密全履歴検証および公式両 salt 検証
python ANGLE/Validation/exact.py candidate_3113_128q_dfthcsos
python official_verifiers/dfthcsos/verify.py candidate_3113_128q_dfthcsos --shots-per-address 64
python official_verifiers/dfthcsos/verify.py candidate_3113_128q_dfthcsos --shots-per-address 64 --salt notebook-verification
```
