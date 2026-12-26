# Chemistry (`dfthcsos`) 3,064 paid · 128Q（全4 Bank H130 実回路化・公式両salt検証PASS）

PR #703（3,068 paid・公式費用 238,357,307.76）で提案された **Method A（完全行2本再分割による $\dim H = 130$）** について、**Bank 1・5・7・11 の全4本を 214 paid @ 128Q の実 KMB として完全合成**しました。

## 1. 検証済み成果（PR #703 比）

| 指標 | PR #703 | 今回 | 改善量 |
|---|---:|---:|---:|
| 実行 paid（全測定分岐確定） | 3,068 | **3,064** | **−4.0** |
| 公式費用（両 salt 64-shot） | 238,357,307.76 | **238,205,463.64** | **−151,844.12** |
| 総 Toffoli | 12,558 | **12,550** | **−8** |
| ANGLE 最大幅 | 128Q | **128Q** | 維持 |
| 反応深度 (`reaction_depth`) | 1,098 | **1,097** | **−1** |
| HMR / pass | 1,412 | **1,398** | **−14** |
| 総命令数 (`num_ops`) | 547,854 | 577,829 | +29,975 |

### Bank 別内訳（変更4 Bank）

| Bank | PR #703 | 今回（H130） | 幅 | ops | HMR | depth | 実 KMB SHA-256（決定論的再現一致） |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 215 | **214** | 128Q | 64,546 | 120 | 96 | `689ec642727bcf1051402c8075db1dac8187e8b212701f290b75faf5c39c2510` |
| 5 | 215 | **214** | 128Q | 65,124 | 120 | 98 | `0ddbbaf255f7d2daa9be078ae17a4c831769a9d6b0b97e3914db7cfc080ec083` |
| 7 | 215 | **214** | 128Q | 65,349 | 120 | 99 | `6e16c77553c2e23c5c3f8a1bfdf4e2ddbcc4dfff2cdd63df0e6da932ddfc186e` |
| 11 | 215 | **214** | 128Q | 65,923 | 120 | 94 | `211ce126797de7429b147edfd5823d8de61e6943b8f0ef1212d99b76b0657c6a` |

## 2. 公式検証・再現検証

- `Validation/exact.py`: **PASS**（`36,570` 全遷移・`all_histories: true`・`max_angle_width: 128`・`angles_toffoli_per_pass: 3064`）
  - 提出 SHA-256: `4b8dffdcc8a24ca5d324710f5ef1e3991b2d320e455ffdf9069d9520e01c7070`
- 公式 `verify.py --shots-per-address 64` (`default`): **PASS**, `score = 238205463.64239302`（78,016 shots）
- 公式 `verify.py --shots-per-address 64 --salt notebook-verification`: **PASS**, `score = 238205463.64239302`（78,016 shots）
- 変更 4 Bank の決定論的再生成（`certs/angle_k_{1,5,7,11}_h130_replay.json` → `solver/emit_h130_methodA.py`）: **4/4 SHA-256 完全一致**

## 3. 今回の突破口（PR #703 からの進展）

1. **Stage 3B 全 38 ストリーム積を Stern-ISD (`cover_isd.c`) で 1〜2 秒で完全解読**
   - PR #703 で残課題だった Bank 1 の残り 34 ストリーム積（および Bank 5・7・11 の全 38 積）を、群圧縮ではなく 233 行上の直接 ISD 探索で各切断 `0.02〜0.11` 秒（1 Bank あたり合計 1〜2 秒）で解読。
   - `emit_h130_methodA.py` で `p1 = a10 ^ delta` のストリーム途中消去 (`retire_p1_in_stream=True`) を適用し、`peak_G = 99 (128Q)` を厳密維持。
2. **多マスク `K × K` 二段ブースター (`kxk_boost.c`) による `|K| = 65 → 67` 突破**
   - PR #703 で Bank 5・7・11 が `70/71/68` 次元で停滞していた主因は、`U_base + pre[:1]` の群内定数部分空間 `|K| = 65` に対する `T` 内の固定 `K` 方向が 0 本であり、単一マスク固定では `exact_class` の余裕度 `sc` が `-10` まで低下することだった。
   - `s2all` で 107 短行の有効補間マスク空間 `pa`（99〜101 行が複数マスク、計 448〜502 マスク）を復元し、126 完全行上の線形連立方程式 + 12 コア OpenMP (`kxk_boost.c`) で `|K|` を **65 → 67（Bank 1 の 66 よりさらに +1、`sc` を +6 押し上げ）** かつ `multi >= 47` を維持したまま引き上げた。
   - この結果、残る全ステップ `70 → 92` が `selmany + tight_joint (timeout=6s) + cover_isd` で Bank あたり **約 73〜114 秒** で一気に完了した。

## 4. 次の目標（3,050 paid 突破に向けた多行分割 `k = 4, 8` の発見）

Method A の 2 行分割（`k = 2, dimH = 130, 214 paid`）を **$k$ 行分割** に一般化すると、

$$\dim H = (128 - k) + 4 = 132 - k,\qquad \text{paid} = 216 - k$$

となる。さらに $a \ge 1024$（元短行 99 本）上では $a_8 = a_9 = 0$ が恒等的に成立するため、$a_8$ または $a_9$ を第 1 因子に含む 2 ゲート連鎖（例: $v_1 = a_8 \cdot \text{fix}_{14}[10]$, $\delta_4 = v_1 \cdot \text{fix}_{14}[13]$）は元短行上で自動零となる。

Bank 1 上で実データ検証したところ、未最適化の `plan1` 順序のままでも
- `k = 4 (H128 = 212 paid, -3 paid/Bank)`: `peak_G = 96 <= 99 (128Q)`（3Q 余裕）
- `k = 8 (H124 = 208 paid, -7 paid/Bank)`: `peak_G = 100`（1 順序改善または `low_defer` で `<= 99`）

を確認済みであり、引き続き Bank 1・5・7・11（および Bank 0）への `H128 / H124` 適用で 3,050 paid 突破を狙う。

## 5. 収録ファイル

- `submission_3064_128q_h130.zip` — 検証済み提出 ZIP（15 KMB + `submission.npz`）
- `certs/angle_k_{1,5,7,11}_h130_replay.json` — 4 Bank の決定論的再生成証明書
- `solver/` — `emit_h130_methodA.py`, `solve_methodA_bank.py`, `kxk_boost.c`, `selmany.cpp`, `tight_joint.c`, `cover_isd.c`
- `receipts/` — `exact_verify.json`, `verify_default_64.json`, `verify_notebook_64.json`
