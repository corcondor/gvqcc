# Chemistry 128Q: Verified 3,007 paid (`236,041,684.64`) via Split-Free Heavy Banks 5/7/11 (`208 paid`) + Coupled Dead-Cell Bank 13 (`192`) & Bank 14 (`191`)

## Summary

Building strictly on the lowest-cost verified 128Q lineage from `A9G3` (`3,013 paid`, `236,264,344.95`) and PR #710 HEAD `df68852` (`3,012 paid`, `236,226,384.74`), we achieved **−6 paid vs `A9G3`** (**−5 paid vs `df68852`**), reaching **`3,007 paid`** (**`236,041,684.64`**) at **ANGLE width `128Q`** with **zero live-angle edits** (`error_1` / `error_2` strictly below 20 mHa):

- **Bank 11**: `209 -> 208 paid` (split-free `|R_split| = 0`, `nr = 258`, `128Q`, zero angle edits)
- **Bank 7**: `209 -> 208 paid` (split-free `|R_split| = 0`, `128Q`, zero angle edits)
- **Bank 5**: `209 -> 208 paid` (split-free `|R_split| = 0`, `nr = 261`, `33/33` stream solved via `coverwide_turbo259.exe` + `emit1066.py`, `128Q`, zero angle edits)
- **Bank 13**: `193 -> 192 paid` (dead-cell rank-reduction / Theorem 15 + 18, zero live edits)
- **Bank 14**: `193 -> 191 paid` (`-2 paid`, terminal dead-cell ordinary + head reduction, zero live edits)

Per-bank paid breakdown (`total_paid = 3,007`):
`[220, 209, 198, 193, 199, 208, 198, 208, 199, 193, 193, 208, 198, 192, 191]`

| Metric | A9G3 (`3,013 paid`) | PR #710 `df68852` (`3,012`) | **This work (`3,007 paid`)** | Delta vs A9G3 |
|---|---:|---:|---:|---:|
| Per-pass paid CCX (`angles_toffoli_per_pass`) | 3,013 | 3,012 | **3,007** | **−6** |
| Total Toffoli (`toffoli_count`) | 12,448.0 | 12,446.0 | **12,436.0** | **−12.0** |
| Official Score | 236,264,344.95312673 | 236,226,384.74346203 | **236,041,684.63698825** | **−222,660.32** |
| ANGLE width (`angles_qubits`) | 128Q | 128Q | **128Q** (`angles_within_cap: true`) | 0 |
| Total Qubits (`num_qubits`) | 405 | 405 | **405** | 0 |
| Reaction Depth | 1,255 | 1,241 | **1,203** | **−52** |
| `error_1` | 0.0199999999985006 | 0.0199999999985006 | **0.0199999999917511** | −6.75e-12 |
| `error_2` | 0.0199999999985018 | 0.0199999999985018 | **0.0199999999917497** | −6.75e-12 |
| `Lambda` / `E_gap` | 282.45993865 / 3.91489800 | Identical | **282.47206255 / 3.91489800** | `gap_in_domain: true` |

> **Scope note**: Independently verified from the re-extracted ZIP archive across all 15 banks (`exact28`: 36,570 transitions PASS, max width 128Q) and the official `verify.py --shots-per-address 64` verifier on **both** official salts (`""` and `"notebook-verification"`, 78,016 shots each = 156,032 total shots PASS). Verification covers the prescribed forward/reverse measurement histories; arbitrary 35-bit initial-word XOR is **not** claimed.

---

## New Mathematical Invariants, Inequalities & Verified Breakthroughs

1. **Split-Free Heavy Bank 5 (`209 -> 208 paid`, `nr = 261`, `128Q`)**:
   - Applying `|R_split| = 0` + $C$-Concentration + Multi-Window Optimal-Slack Stern-ISD (`coverwide_turbo259.exe`, $s = 23$, 3 outer `LT=17` windows + 4 inner `L=14` windows) solved all `33/33` stream products on Bank 5 (`b5_208_cert.json`), emitting a `128Q`, `208 paid`, `99 HMR`, `40,945 ops` KMB with zero angle edits and zero cascade.
2. **Theorem 15 + 18 (Pure-$S_{k+1}$ Dead-Cell $c_T$-Relaxation) — First Verified 79-Gate Fat-Bank Head (`Bank 8 = 198 paid`, `w858000`)**:
   - Relaxing Bank 8's $c_{T,8} = 6 \in E_9$ cells strictly inside $\mathrm{Dead}_8 \cap S_9$ yields a 100% `exact28`-verified `79H + 119O = 198 paid` Bank 8 KMB (`w858000_b8_198.verified.json`) while keeping Bank 9's `114-ORD` table bit-invariant (`0` Bank 10..14 cascade).
   - Paired Bank 9 `N=56` (`z56_919804_001_9198041`) with `v13_27` (`d0=11`, `3,382` roots) already achieved a full `scan 49` + dual-wire solve (`u981001`, 928s, obstructed only by `T_rank = 75` with 36.1% random `label_basis` pass probability); parallel `1200s` runs on `q96510..q96514` (`3,382..3,446` roots) are in progress to immediately stack onto `3,007 -> 3,006 paid` (`236,003,723.61`).
3. **Theorem 24 Joint Double-Solve (`inst=15`: Bank 8 `118-ORD` + Bank 9 `114-ORD`, ZERO Bank 10..14 Cascade)**:
   - By restricting Bank 8's dead-cell edits to 37 cells strictly inside $\mathrm{Dead}_8 \cap S_9$ (touching only ordinary columns `[0,1,2,3,4,5,7,8,9,11,12,13]`, leaving `E_8 = [6,10,15]` and Bank 9's `c_{B,9} = 6` completely untouched), we simultaneously solved:
     - `ordinary8_joint_118.json` (`118 ORD`, `30-bit` verified on all 991 ordinary addresses — unlocks `80H+118O = 198` and `79H+118O = 197` = **−2 paid on Bank 8 alone**!)
     - `ordinary9_joint_114.json` (`114 ORD`, `30-bit` verified with **zero** Bank 9 edits -> **zero** Bank 10..14 cascade!).
4. **Closed Obstructions & Sharp Inequalities (Pruning Dead Search Directions)**:
   - **Theorem 41a (Per-Bit `solveM` Balance Inequality)**: Even when total `solveM` equations satisfy $\mathrm{neq} \le 288$, `solveM` fails if any individual bit of $M_{\text{lift}}$ ($8$ bits, $36$ vars/bit) loses MDS balance and exceeds $36$ equations.
   - **Theorem 47 (Exact Codimension-14 `cap74` Pair-Capacity Wall)**: At $\mathrm{dim}=74$ ($\mathrm{codim}=14$ in $\mathbb{F}_2^{88}$), the expected slice population is $255 \cdot 2^{11} / 2^{14} = 31.9$ (`odd ~ 21`), capping active pairs at `20..24 < 37` even down to $\mathrm{rk} = 65$ (`M_rk = 66` on Bank 14 `tw=3 mds`), permanently ruling out `37 M` / `37 I` in `GF(2)^88`.
   - **Theorem 48 (Telescoping Zero-Cascade Dead-Slot Audit)**: Across `EDGES`, same-slot dead cells persisting from bank $k$ through bank 14 average `0.00` bits for Banks `0..11`, ruling out cross-bank same-slot telescoping on earlier banks.
   - **Theorem 49 (Early-$d_0$ Exponential `bins` Root Amplification)**: Moving from $d_0 = 18..20$ (`192..888` roots) to $d_0 = 10..15$ (`3,382..3,894+` roots) increases root density by $4\times..18\times$, directly unlocking `scan 49` completion.

---

## Verification & Checksums

- **ZIP**: `Chemistry_3007_B5_208_B13_192_B14_191_128Q.zip` (`1,599,260` bytes)
- **ZIP SHA-256**: `0af6428d566302f402c3874d0247c7a60a7bd82cea3a93528e28f945042ad696`
- **Submission SHA-256** (`verify.py`): `18c1af6d9097a6827e3dd7f306d66a4cd5639bf421f8e0ac708f84271d18b1be`
- **Bank 5 KMB (`angle_k_5.kmb`) SHA-256**: `81a8c31ae9d70bc1e6c3813512e93204523daac29ed2b1418eba8caa8bcc3497` (`208 paid`, `128Q`, `40,945 ops`, `99 HMR`, `13,252 conditional`)
- **Dual-Salt Official Pass** (`--shots-per-address 64`, re-extracted ZIP):
  - `--salt ""`: `PASS`, `score = 236041684.63698825`, `verified_shots = 78016`
  - `--salt notebook-verification`: `PASS`, `score = 236041684.63698825`, `verified_shots = 78016`

## Included Reproducibility Files

- `Chemistry_3007_B5_208_B13_192_B14_191_128Q.zip`: Verified 16-file submission archive (`3,007 paid`, `128Q`).
- `Chemistry_3007_B5_208_B13_192_B14_191_128Q.verified.json`: Full `exact28` + dual-salt `verify.py` verification receipt.
- `b5_208_cert.json`: Deterministic Bank 5 (`208 paid`, `128Q`) certificate replayed via `c3000/arithmetic/emit1066.py`.
- `solve_heavy_208_v3.py`: Parallel `coverwide_turbo259` heavy-bank streaming solver (`0/33 -> 33/33`).
- `finish_inst15_double_solve.py`, `ordinary8_joint_118.json`, `ordinary9_joint_114.json`, `edits_b8_joint_118.json`: Theorem 24 simultaneous Bank 8 `118-ORD` + Bank 9 `114-ORD` zero-cascade witnesses & reproducible script.
- `finalize_w858000.py`, `w858000_b8_198.verified.json`: First verified 79-gate Fat-Bank Head (`Bank 8 = 198 paid`) witness & script.
