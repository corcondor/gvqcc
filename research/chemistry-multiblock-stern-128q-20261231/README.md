# Chemistry 128Q: Contiguous Multi-Block Rank Certificates, Structural Invariants, and Stern-MITM Sub-3,013 Search (2026-12-31)

## Baseline and Scope

- **Current verified lowest-cost baseline (unchanged)**: **`A9G3 = 236,264,344.95`** (`3,013` paid/pass, `ANGLE 128Q`, `(R=9, B=127, C=45, brot=7, J=5)`, specified forward/reverse transitions, arbitrary 35-bit initial-word XOR not guaranteed).
- **No new verified submission ZIP is added in this commit.** Official score `< 236,000,000` and verified `< 3,013 paid` circuits remain open; all partial constructive checkpoints below are explicitly separated from official scores.

---

## 1. Certified Contiguous Multi-Block Interval Rank Lower Bounds (`bounds/`)

### Theorem (Contiguous Multi-Block Interval Inequality)

In the Gram-whitened QR frame $(A_\pi, C_\pi)$ of a block ordering $\pi \in S_9$ of the $R=9$ blocks ($127$ columns each, $1143$ total columns in $\mathbb{R}^{2926}$), every contiguous interval $[a, b) \subseteq \{0, \dots, 8\}$ of length $k = b - a$ satisfies:
1. **Strict lower-triangular coupling**: blocks $(i, j)$ with $i \in [a,b)$ and $j < a$ vanish identically for every diagonal-block factorization $X = \sum_{r=0}^{8} U_r B_r U_r^\top$.
2. **Multi-block rank bound**: for any factor with $\operatorname{rank}(B_r) \le C$ per block, the $127k \times 127k$ diagonal super-block $M_{[a,b),[a,b)} = \sum_{r \in \pi([a,b))} L_{[a,b),r} B_r R_{r,[a,b)}$ has rank at most $kC$.

Averaging staggered $2$-block partitions `[(0,2),(2,4),(4,6),(6,8),(8,9)]` and `[(0,1),(1,3),(3,5),(5,7),(7,9)]` across the 7 orderings from `relax.py` yields a strictly tighter dual relaxation than single-block ($k=1$) partitions, self-certified directly on the physical $2926 \times 2926$ two-body matrix $F$ with $\lambda_{\max}(Q_r^\top \operatorname{sym}(W_{\text{avg}}) Q_r) < 0$ for all $r=0,\dots,8$.

### Verified Certified Results (`A9G3` fixed angle table, exact $2926 \times 2926$ dual audit)

| Certificate | Terms | `leakage` | `C=40` (mHa) | `C=41` (mHa) | `C=42` (mHa) | `C=43` (mHa) | `C=44` (mHa) | `C=45` (mHa) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PR #710 `tr44.json` (7-ord 1-blk) | 7 | `< 0` | — | — | — | — | `19.08196` | — |
| PR #710 7-ord 1-blk (`C=42` target) | 7 | `< 0` | — | — | `19.62297` | — | — | — |
| `test_multiblock_theorem.py` `PR710-1blk` (3-ord, 260 it) | 3 | `-1.00e-13` | — | `19.66762` | `19.46657` | — | `19.05869` | — |
| `test_multiblock_theorem.py` `NEW-MultiBlk-44` (3-ord, 260 it) | 6 | `-1.00e-13` | — | `19.76567` | `19.54621` | — | `19.10067` | — |
| `test_multiblock_theorem.py` `NEW-MultiBlk-42` (3-ord, 260 it) | 6 | `-1.00e-13` | `20.26318` | `19.94499` | `19.62191` | — | — | — |
| **`cert_7ord_2blk_C44.json` (7-ord staggered 2-blk, 360 it)** | **14** | **`-1.00e-13`** | **`20.01090`** | **`19.79519`** | **`19.57728`** | **`19.35706`** | **`19.13439`** | **`18.90918`** |
| **`cert_7ord_2blk_C42.json` (7-ord staggered 2-blk, 360 it)** | **14** | **`-1.00e-13`** | **`20.30418`** | **`19.98941`** | **`19.66972`** | **`19.34484`** | **`19.01448`** | **`18.67835`** |

- **`C=44` certified lower bound improved from `19.08196 mHa` to `19.13439 mHa` (`+0.05243 mHa`, primal `19.14735 mHa`, duality gap `0.013 mHa`)**.
- **`C=42` certified lower bound improved from `19.62297 mHa` to `19.66972 mHa` (`+0.04675 mHa`, primal `19.68753 mHa`, duality gap `0.018 mHa`; simultaneously certifies `C=40: 20.30418 mHa` and `C=41: 19.98941 mHa`)**.

---

## 2. New Mathematical Invariants and Negative Witnesses (`invariants/`)

1. **Full-Domain Shifted Zero-Fiber Invariant (`invariants/test_b4_b8_delete.py`)**
   - Closes the representative-shift loophole noted in `ZERO_FIBER_ja.md` across **all 10 light banks** of `A9G3`.
   - Defines $d_{\mathrm{full}}(f) = \dim(H + f \cdot H + T) - \dim(H + f \cdot H)$ over all 4 shifted representatives ($1 \oplus t_i$, $1 \oplus (\neg a \wedge b)$, $1 \oplus (a \wedge \neg b)$, $1 \oplus (\neg a \wedge \neg b)$) for all `1,164` tail products (`4,656` total checks).
   - **Result**: $d_{\mathrm{full}}(f) = m - 1$ for all `4,656 / 4,656` shifted representatives (`0` deletions possible under fixed light-bank prefix/tail linear span).

2. **Signed-Graph $O(45)$ Frustration Tightness & Energy-Cost Law (`invariants/diagnose_4_fronts.py`)**
   - Exact identity: $2\Lambda - E_{\mathrm{gap}} = 559.132473 + 2\operatorname{Tr}(h'_{1,+}) + \bigl(2\Lambda_2 - \tfrac{1}{2}\sum W^2\bigr)$.
   - Measured on `A9G3`: $\Lambda_2 = 268.5892$, Gram lower bound $\mathrm{lo}(G) = 268.5888$, cut bound `268.5888`; total remaining $O(45)$ frustration excess is only **`0.0003`** (`~142` score points).
   - At fixed `(9, 127, 45, brot=7, J=5)` and `A9G3` angles/coefficients, crossing `< 236,000,000` requires **`paid <= 3,006`** (`-7 paid` vs `A9G3`, at `37,960.21` score/paid).

3. **Koszul-Band $J$-Batch Trade-Off Law (`invariants/test_front1_j_and_bridge.py`)**
   - Exact ceiling $o \le 2H / (2k - 1)$ with $Q_{\mathrm{total}} = 370 + 7J$ and $\mathrm{ang\_temp} = 117 - 7J$; confirms `A9G3`'s bit-0 light-bank seed copying (`1->2..4`, `5->6`, `7->8..10`, `11->12..14`) and `b5 ^ b6` quadratic basis.

4. **Bank 1 `121`-Fiber Phase-Wall Removal (`invariants/test_cubic_phase_unlock.py`)**
   - Shows the linear phase restriction $(z+x) + w + y \cdot l = \text{const}$ in `c3000/phase_faces` is unnecessary: all `19` middle cuts are `2/2` quadratically erasable and `3/5` random singleton completions achieve full `127/127` terminal closure with `0` `CCZ`.

5. **Zero-Paid-Gate `CX` Permutation & `(R=9, B=105)` Negative Witnesses (`invariants/build_a9g3_cache_and_test_cx.py`)**
   - Moving even 4 boundary rows via `CX(a_8, a_0)` degrades `A9G3` `C=44` two-body error from `20.579 mHa` to `39.133 mHa` (`8..60` rows: `419..2424 mHa`).
   - Pruning `A9G3` to `(R=9, B=105, sel=10)` gives `e2 = 356.91 mHa` even at unconstrained `C=105`.

6. **Split-Pair Inductive Inseparability Theorem (`invariants/prove_split_pair_obstruction.py`)**
   - **Theorem**: If two distinct rows $r_1 \ne r_2$ evaluate identically on all prefix pure-high coordinates $U_0$, then by induction every pure-high Boolean product $p_t = a_t \odot b_t$ with $a_t, b_t \in \operatorname{span}(U_0, p_1, \dots, p_{t-1})$ evaluates identically on $r_1$ and $r_2$. Hence $r_1, r_2$ must share an identical full-$H$ assignment in $\mathrm{roots}[r_1] \cap \mathrm{roots}[r_2]$; if $\mathrm{roots}[r_1] \cap \mathrm{roots}[r_2] = \emptyset$, **zero** pure-high stream solutions exist for any stage ordering, delay, or overwrite.
   - **Exact Audit Results**:
     - `b1059_11b/u92` (Bank 11, `nr=259`): **1 proven impossible pair** `(228, 229)` (`1069` vs `1085`, `|c1|=6, |c2|=9, common_full_H=0`). Explains both `str1068_11b.log` (525 misses at `stage 3`) and `solve_b11_208.py` (98 misses at `stage 3 idx=1`, where `dim(quad(X)) = 256/257` and `y_2 ∉ quad(X)`).
     - `b1059_11a/u92` (Bank 11, `nr=263`): **5 proven impossible pairs** (`common_full_H=0`).
     - `b1059_7a/u92` (Bank 7, `nr=264`): **5 proven impossible pairs** (`common_full_H=0`).
     - `b1059_5a/u92` (Bank 5, `nr=265`): **4 proven impossible pairs** (`common_full_H=0`).
     - `b1059_1a/u92` (Bank 1, `nr=265`): **4 proven impossible pairs** (`common_full_H=0`).
     - Root cause: `corner1055.py`'s `split()` duplicates `orig[j]` across both halves of every split pair in `U[0..91]`.
     - **Positive contrast — Bank 0 (`cz739full_743.json`, `nr=249, |U0|=87`)**: **`0` `U_0`-collision groups (`[]`)** — completely free of this obstruction.

---

## 3. Enhanced Stern-MITM Solvers and Partial Sub-3,013 Checkpoints (`stern/`)

> **Note**: Both checkpoints below are **partial** (incomplete streams, not yet emitted to `.kmb` or verified by `verify.py`). They establish algorithmic progress beyond prior archived logs, not new official circuit scores.

1. **Bank 0 at `219 paid` (`-1` vs `A9G3`'s `220`) — `stern/solve_b0_219.py`, `stern/cover256_fast.c`, `stern/b0_219_state.json`**
   - Target root: `c3000/zero/cz739full_743.json` (`0 / 6,095` diffs vs `A9G3` Bank 0, `249` rows `= 126` full `+ 88` pairs `+ 35` singletons, `8,907` stored singleton roots, all 22 cuts verified `single_rem = [True, True, True]` in `stern/check_b0_219.py`).
   - Fixed `cover256.c`'s hardcoded `d < 39` cutoff (which rejected `15/15` rounds at `nr=249, dim(U)=86`) in `cover256_fast.c` and applied forward-order inductive root-agreement + `stream_delay` + `stream_overwrite` + parallel max-entropy hit selection.
   - **Progress**: Advanced from prior `8/43` (`ty741a8`) and `9/43` (`zret762c.log`) to **`12/43`** (hitting up to `nr=247` in 180s; paused at 1800s budget at `cut=6 idx=1, nr=249`).

2. **Bank 11 at `208 paid` (`-1` vs `A9G3`'s `209`) — `stern/solve_b11_208.py`, `stern/coverwide_mitm2.c`, `stern/b11_208_progress.json`**
   - Target root: `c3000/arithmetic/b1059_11b/u92` (`n_f8=122, nr=259, lenU=92/92, dim(U)=91, dim(Y)=94`, `1,219` addresses verified, `emit1066.py` plan already passing).
   - Built `coverwide_mitm2.c` (5-word AVX2, `nr <= 320`, `LT_BITS=10` pure weight-2 outer Stern-MITM shifting outer target weight mean by `-3.0` bits): `1.40s` vs `6.07s` for `coverwide.exe` (`4.3×` faster) while reaching `wt:d = 48:43` (`+2` higher `d` than `coverwide.exe`'s `50:41`) on `plan[3]` at `nr=259` (`stern/diag_b1059_11b.py`).
   - **Progress & Exact Diagnosis**: Combined with forward-order 12-thread max-entropy root selection, broke past `str1068_11b.log`'s `4/33` wall in `63.8s` (`5/33`, `remaining = 38` roots vs `35` at `4/33`), and then exposed the exact **Split-Pair Inductive Inseparability Obstruction** (Section 2.6 above) proving that all five `b1059_*/u92` roots have **zero** pure-high stream solutions due to `corner1055.py` duplicating `U_0` coordinates across split pairs.

---

## 4. Files and Integrity

See `SHA256SUMS` in this directory for exact SHA-256 digests of all 21 recorded files.
