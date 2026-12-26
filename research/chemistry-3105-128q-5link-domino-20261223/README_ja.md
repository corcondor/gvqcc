# Chemistry (`dfthcsos` / ANGLE) 3,105 paid @ 128Q（公式費用 239,761,865.87495688 — 2.4億突破）

算術繊維長方形論（Arithmetic Fiber-Rectangle Theory）に基づく **1-Gate 6145 繊維分割（`dim(H) = 137`, `dim(G_active) = 143`）＋全列挙 `tbl0` による 11 ゲート 4 連鎖ビーム吸収（`U_25`）＋0 追加ゲート第 5 連鎖 `v4` による `preparekill` 相転移突破＋前方貪欲モジュラー則ストリーミング** により、Bank 1・5・7・11 の全 4 バンクを前回の `224 paid @ 128Q`（PR #697）からさらに **`222 paid @ 128Q`**（各 `-2 paid`、計 **`-8 paid`**、V9 比 **`-16 paid`**、Q86 親比 **`-19 paid`**）へ同時に圧縮しました。

15 バンク全 36,570 遷移の厳密全履歴検証（`Validation/exact.py`）および公式検証器の両 salt（各 78,016 shots、計 156,032 shots）に完全合格し、**公式スコア `239,761,865.87495688`（初の 2.4 億切り）**を達成しました。

## 1. 検証済みスコア比較

| 版 | 片道 ANGLE paid | 最大 ANGLE 幅 | 総 Toffoli | 反応深度 | 公式検証器費用（両 salt 一致） | 前回 PR #697 比 | Q86 親比 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Q86 親 | 3,124 | 128Q | 12,670 | — | 240,483,148.64816847 | +417,594.53 | 基準 (0) |
| PR #696（Bank 4・6） | 3,122 | 128Q | 12,666 | — | 240,410,565.23457628 | +345,011.12 | -72,583.41 |
| V9 採用版（Bank 4・6・8） | 3,121 | 128Q | 12,664 | 1,189 | 240,369,242.35595740 | +303,688.24 | -113,906.29 |
| PR #697（Bank 1・5・7・11 = 224） | 3,113 | 128Q | 12,648 | 1,170 | 240,065,554.11545715 | 基準 (0) | -417,594.53 |
| **本採用版（Bank 1・5・7・11 = 222）** | **3,105** | **128Q** | **12,632** | **1,123** | **239,761,865.87495688** | **`-8 paid` / `-303,688.24`** | **`-19 paid` / `-721,282.77`** |

- **Submission SHA-256**: `491db128d6f7de240fa74a6ca0840602337b73572d0120e6445f25309d9542d1`
- **ZIP (`Chemistry_3105_128Q_verified_dfthcsos.zip`) SHA-256**: `c9086eb5db4bab130111a581d3be20797d29d054e285b3ae6e01145631f78cb8`
- **総量子ビット数**: `405Q`（`angles_within_cap: true`、`angles_qubits: 128`）
- **厳密全履歴検証 (`Validation/exact.py`)**: `status: PASS`, `transitions: 36570`, `all_histories: true`, `hmr_per_pass: 1434`（PR #697 比 `-8`）、`reaction_depth: 1123`（PR #697 比 `-47`）
- **公式両 salt 検証 (`verify.py --shots-per-address 64`)**: `default` / `notebook-verification` ともに `PASS`（各 78,016 shots、計 156,032 shots、`error_1 = 0.019999999980000287`, `error_2 = 0.019999999980000065`, `gap_in_domain = true`）

### 変更対象 4 バンクの個別内訳

| Bank | PR #697 (`paid / width / hmr / depth`) | 本採用版 (`paid / width / hmr / depth`) | PR #697 比差分 | SHA-256 |
|---:|---|---|---|---|
| 1 | `224 / 128Q / 129 / 111` | **`222 / 128Q / 127 / 95`** | `-2 paid, -2 HMR, -16 depth` | `fb89d72452bc3f212b65cfb154a00e9512b764d5d561b5274e01e29ab57006b3` |
| 5 | `224 / 128Q / 129 / 109` | **`222 / 128Q / 127 / 99`** | `-2 paid, -2 HMR, -10 depth` | `aede82f66c84d03566adc66c69b6fb273a65a4cd5211e67f4a6796c810148f5e` |
| 7 | `224 / 128Q / 129 / 111` | **`222 / 128Q / 127 / 95`** | `-2 paid, -2 HMR, -16 depth` | `50e392234a544a4d98b911d46e51f5e61531cf094f5e9e7f53074fae16c48dbf` |
| 11 | `224 / 128Q / 129 / 106` | **`222 / 128Q / 127 / 101`** | `-2 paid, -2 HMR, -5 depth` | `eddb792879cd5be402340ca19027bc4c9a86faf9e80922ab964abd8bc00208ce` |

---

## 2. 算術繊維長方形論における 5 つの新定理とブレイクスルー

### (1) 1-Gate 6145 繊維分割（`dim(H) = 137`, `dim(G_active) = 143`, `paid = 222`）
高次マスクに `p1_fix14_mask = 6145`（`p1 = a_10 & (1 ^ tag_2 ^ tag_3)` の単一 Toffoli 表現、`p2 = p1 & a_5`, `p3 = p1 & a_6`）を採用すると、1,219 住所は
- 完全 8 列行 `full8 = 134`、4 列行 `s4 = 6`、2 列行 `s2 = 60`、1 列行 `s1 = 3`（計 `nr = 203` 行）
に分割されます。純高次空間次元は **`dim(H) = 137`**（PR #697 比 `-2`）となり、生成ゲートは `137 - 14 + 4 = 127`、混合積 95 個と合わせて **`127 + 95 = 222 paid`** を達成します。`p1` を `L7` 生成前に即座に HMR 消去することで、有効空間次元は **`dim(G_active) = 143`**（`136 + 7`）へ落ちます。

### (2) `preparekill(R_f, 47)` の 5 連鎖相転移定理（`dim(H_5) >= 49 > codim(L_fin) = 44`）
`G_143` 上の最終生存空間 `L_fin`（99 次元）の余次元は `143 - 99 = 44` です。固定線 `fix14` から出発する末尾ドミノの二次積連鎖長 `k` に対し、連鎖空間 `H_k` の次元は
- `k = 3`: `dim(H_3) = 18 < 44`（50/129 で停止）
- `k = 4`: `dim(H_4) = 33〜35 < 44`（51/128 で停止）
- **`k = 5`: `dim(H_5) = 49〜53 > 44`**（`L_fin` と `>= 5` 次元で非自明に交差し、`52 -> 83 -> 129/129` へ雪崩消去）
という明確な相転移を起こします。すなわち、保護線ゼロ（`n_prot = 0`）のまま `128Q` で最終消去を通す必要十分構造は **5 連鎖ドミノ（`v0..v4`）** です。

### (3) 正確ストリーミング幅定理と前方貪欲プレフィックス順序（`m_0 + |t_pad| >= 74`, `dom_keep = []`）
`dim(G_active) = 143` において `L_start = 99`（`128Q` 上限）を全 95 ゲートにわたり厳密維持するには、プレフィックス長 `len(pref) <= 21` すなわち **`m_0 + |t_pad| >= 74`** が必要です。`Dual-Flag s = (2, 0), N_A = 62, m_0 = 33, rk_f = 78` のもとでは：
- `dom_keep = []`（`|t_pad| = 41`, `17 + 41*2 = 99`）とし、
- プレフィックス順を後方貪欲ではなく**前方貪欲（`opt_pref_fwd`：最初の数ステップで `rank(need)` を `-2` ずつ落とす）**に構成し、`right[33] <= 140` を満たす Stage 0 種を選別することで、
4 バンクすべてで **`TRUE_PEAK == 99 (128Q EXACT)`** が成立します。

### (4) 全列挙 `tbl0` による 11 ゲート 4 連鎖ビーム吸収（`U_25`）と 0 追加ゲート第 5 連鎖 `v4`
5 連鎖すべてを `U_71` の内側に収めつつ Stage 1B の自由度を保つため、以下の 2 段構造を実装しました（`src/solve_bank_222_128q.py`）：
1. **全列挙 `tbl0` + 幅 2 ビーム探索（8〜12 秒）**: `Q_0(fix14) ∩ H_140` 内の全正準単積 `~133k` 本を 1.2 秒で全列挙し、連鎖基底の線形結合から **4 連鎖 `v0..v3` をわずか 11 ゲート（`2 + 3 + 3 + 3` -> `U_25`）** で吸収します。これにより `dim(U_25 + first_33) = 89 < 90`（`nK = 14`）となり、`U_25 -> U_26` の 1 自由ステップで毎回新鮮な `T_90` を生成しつつ `d = 31 -> 32` の `T90_lock`（`nK = 9`）を安定突破します。
2. **0 追加ゲート第 5 連鎖 `v4` の事前計算と `d = 71` 強制**: `H_140` 上で **`v4 ∈ span(fix17 + t0123)`（追加ゲート数 0）** となる第 5 連鎖を事前発見し、Stage 2 の最終段 `d = 71`（32 次元核）で 1 本の線形方程式として強制します。これにより `dim(H5_199) = 49`・`|t_support| = 37〜38 <= 41` を達成し、**Stage 2 を通過した第 1 候補で 4 バンクすべて 100% `preparekill` + `128Q` 通過**となりました。

### (5) 適応的繊維分解 Stage 3A（`target_alg_len = max(81, len(P_T93) - 25)`）
`nr = 203`（`s2 = 59`, `s1 = 4`）では `p2/p3` 繊維分解（`src/solve_3a_alg.c`）の残余ギャップが `GAP = 29` となりますが、目標空間長を適応的に `85`（`T93` との差 25）に設定することで `solve_3a_alg.exe` が約 18〜20 分で 10 本の独立解を一括生成し、続く `T93` 成長・ストリーミング・実 KMB 生成と両方向全 HMR 検証まで **1 バンクあたり約 30〜35 分**で再現可能です。

---

## 3. 収録ファイル一覧

- `Chemistry_3105_128Q_verified_dfthcsos.zip`: 検証済み全 15 バンク＋`submission.npz` 提出アーカイブ
- `src/solve_bank_222_128q.py`: 1-Gate 6145 + Dual-Flag Stage 0 + 全列挙 `tbl0` 11 ゲート 4 連鎖ビーム吸収 + 0 追加ゲート `v4` 強制ソルバー（Bank `1, 5, 7, 11` 対応）
- `src/emit_bank_128q.py`: 適応的繊維分解 Stage 3A + 前方貪欲ストリーミング + 実 KMB 出力・両方向全 HMR 検証器
- `src/solve_3a_alg.c` / `src/solve_s2_omp.c` / `src/target_step_omp.c`: AVX2＋OpenMP C ソルバー群
- `proof/exact_3105.json`: `Validation/exact.py` 15 バンク全 36,570 遷移厳密検証原票
- `proof/official_default_3105.txt` / `proof/official_notebook_3105.txt`: 公式検証器両 salt（各 78,016 shots）生出力
- `proof/SHA256SUMS.txt`: 全収録ファイルの SHA-256 マニフェスト

## 4. 再現手順

```powershell
# 1. C/OpenMP/AVX2 ソルバーのコンパイル（TDM-GCC 64 / GCC）
gcc -O3 -march=native -mavx2 -funroll-loops -fopenmp src/target_step_omp.c -o target_step_omp.exe
gcc -O3 -march=native -mavx2 -funroll-loops -fopenmp src/solve_3a_alg.c    -o solve_3a_alg.exe
gcc -O3 -march=native -funroll-loops -fopenmp        src/solve_s2_omp.c    -o solve_s2_omp.exe

# 2. 任意バンク b in {1, 5, 7, 11} の 222 paid @ 128Q 合成・実 KMB 出力
python src/solve_bank_222_128q.py 7 1
python src/emit_bank_128q.py 7 222

# 3. 15 バンク厳密全履歴検証および公式両 salt 検証
python ANGLE/Validation/exact.py candidate_3105_128q_dfthcsos
python official_verifiers/dfthcsos/verify.py candidate_3105_128q_dfthcsos --shots-per-address 64
python official_verifiers/dfthcsos/verify.py candidate_3105_128q_dfthcsos --shots-per-address 64 --salt notebook-verification
```
