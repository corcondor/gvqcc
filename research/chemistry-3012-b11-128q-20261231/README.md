# Chemistry 128Q: Verified 3,012 paid (`236,226,384.74`) via Split-Free `|R_split| = 0` & Optimal-Slack Multi-Window Stern-ISD

## Summary

Starting from the verified `A9G3` baseline (`3,013 paid`, `128Q`, `236,264,344.95`), we reduced **Bank 11** from `209 paid` to **`208 paid`** ($n_{f8} = 122$, `nr = 258`, `128Q`) at **zero angle change and zero physical error increase** (`submission.npz` bit-identical to `A9G3`).

| Metric | A9G3 (`3,013 paid`) | **This work (`3,012 paid`, B11-208)** | Delta |
|---|---:|---:|---:|
| Per-pass paid CCX (`angles_toffoli_per_pass`) | 3,013 | **3,012** | **−1** |
| Total Toffoli (`toffoli_count`) | 12,448.0 | **12,446.0** | **−2.0** |
| Official Score | 236,264,344.95312673 | **236,226,384.74346203** | **−37,960.21** |
| Official Score vs W15R (`3,012 paid`) | 236,996,297.07 | **236,226,384.74** | **−769,912.33** |
| ANGLE width (`angles_qubits`) | 128Q | **128Q** (`angles_within_cap: true`) | 0 |
| Reaction depth | 1,255 | **1,241** | **−14** |
| `error_1` / `error_2` | 0.0199999999985006 / ...0018 | **Identical** | **0** |
| `Lambda` / `E_gap` | 282.45993865 / 3.91489800 | **Identical** | **0** |

> **Scope note**: Verified for the official prescribed forward/reverse measurement histories on both official salts (`""` and `"notebook-verification"`, 64 shots/address, 78,016 shots each = 156,032 total shots). Arbitrary 35-bit initial-word XOR is not claimed.

## Mathematical Breakthroughs

1. **Split-Pair Inductive Inseparability Invariant (`|R_split| = 0`)**:
   Across all 19 split pairs in the 5 archived `b1059_*` `u92` roots, the intersection capacity $\kappa(r) = |\mathrm{roots}_{\mathrm{full}}(r_1) \cap \mathrm{roots}_{\mathrm{full}}(r_2)|$ is identically `0`, obstructing any pure-high stream continuation. Enforcing strict `|R_split| = 0` together with the **$C$-Concentration filter** ($C \le C_{\min} + 2$) yielded split-free `TERMINAL1056 HEAD PASS` `u92` prefixes on **all 4 heavy banks** (Banks `1, 5, 7, 11`).
2. **Covering-Deficit Streaming + Optimal-Slack Theorem (`coverwide_turbo.c`)**:
   For inner Stern-ISD on a residual complement of $m = n_c - d - L$ random bits, the exact pass probability of `recover_sol` on a weight-$w = d + s$ witness is $2^{-s}$, so the exact solution density $\binom{m}{d+s-p} 2^{-s}$ peaks at $k^* = \lfloor m/3 \rfloor$ ($s \approx 16..22$ for $n_r = 258, d = 41$). Raising slack from `14` to `22` (`wt_lim <= 68`) and reusing each RREF across 4 disjoint inner `L=14` windows and 3 disjoint outer `LT=17` windows solved all `33/33` stream products for Bank 11 (`nr = 258`).

## Verification & Checksums

- **ZIP**: `Chemistry_3012_A9G3_B11_128Q.zip`
- **ZIP SHA-256**: `4b11671102cac9399a5c493e10b30bf943eb4cbae0cf26d2a481d203cb860c7e`
- **Submission SHA-256** (`verify.py`): `ece17913eeeb0b2f89c93fcda8165411353379fd01f34ab5e8f69c79c639896c`
- **Bank 11 KMB (`angle_k_11.kmb`) SHA-256**: `bb3c67c061309673afc36da642931b47747136d5a099777b3817013ad2d9e3ab` (`208 paid`, `128Q`, `39,530 ops`, `98 HMR`, `12,391 conditional`)
- Re-extracted to a fresh directory, verified all 16 file SHA-256 digests, and re-passed `verify.py --shots-per-address 64` on both `--salt ""` and `--salt notebook-verification`.

## Reproducibility Files

- `Chemistry_3012_A9G3_B11_128Q.zip`: Verified 16-file submission archive.
- `b11_208_cert.json`: Deterministic Bank 11 (`208 paid`, `128Q`) certificate replayed via `c3000/arithmetic/emit1066.py`.
- `coverwide_turbo.c`: Multi-window Optimal-Slack AVX2 Stern-ISD solver.
- `run_heavy_zero_split.py`: Parallel `|R_split| = 0` + $C$-Concentration prefix solver (`u74..u92`).
- `solve_heavy_208_v3.py`: Parallel streaming solver driver (`0/33 -> 33/33`).
