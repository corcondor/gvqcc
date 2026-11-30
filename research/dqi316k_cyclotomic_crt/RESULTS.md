# Multiplicative CRT / scope-local affine rank: 316k research only

Base: PR #392, exact raw SHA256 10e625765c1a999b02815e44da4e2143dd1ede6931a3ae6e4a1c312d0954e894, physically regenerated from the adopted original 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.

## New structural experiment: multiplicative coset root splitting
4095=5*7*9*13. For a split square-free locator, within a coset of exponent r modulo d, refine to exponent r+d*j modulo d*k by gcd(P, X^(4095/(d*k))+alpha^(4095/(d*k)*(r+d*j))). Solve remaining quadratic factors by the Artin-Schreier linear equation y^2+y=b/a^2. The reference has a mixed fraction-free small-degree GCD variant. Both C++ source blobs were checked against the locally tested Git blob hashes. No claim of novelty across all literature or all sessions.

Run g++ -O3 -std=c++17 multiplicative_crt.cpp -o crt (or the fractionfree variant), then ./crt panels/panel0.bin panels/batch165_panel.bin panels/panel4.bin panels/zero_panel.bin. Requires existing private regression panels, not committed here. All 1312 inputs passed the reference syndrome/phase checks and all 26 root extraction variants in each executable.

| method | counted variable field products | inverse calls |
|---|---:|---:|
| additive trace, ordinary | 12689935 | 112900 |
| additive trace + quadratic leaf | 11239655 | 100481 |
| multiplicative CRT 5-7-9-13 + quadratic leaf | 10184330 | 224759 |
| multiplicative CRT + mixed fraction-free GCD | 10355218 | 131156 |

These counts are from classical branching, not native quantum gates. The simplified 42*products+224*inverse budget gives approximately 353886 per shot for the last method; this exceeds the old root test budget of approximately 44k static paid and is not suitable as a physical replacement yet. Do not add the classical savings to the full tape.

## Scope-local affine rank physical audit
New full candidate (not adopted) 900Q, static317958, 495790118 ops vs 495793857. 4282 physical changes: 531 unit-controlled CX, 3142 zero CX, 12 linear CZ, 491 zero CZ, 97 equal SWAP, 9 zero Z. Candidate raw SHA256 85ac72d8a46ab2c40e7f9eb630eabde3b779b166d20b46e734147145de1701b3.
Independent AVX512 replay of all eight original and fresh HMR-seed panels, 2624 runs, matches archived #392 binary results. Dense 68 restoration errors and zero input phase errors remain. Ordinary512 paid sum 161837508 unchanged. No extra paid saving. No new HMR replacement in original-tape scan. Rank samples at 118 high-occupancy points show 94 at 900/900; others include 900 nonzero lines at abstract rank 864. Not a physical lower bound, because branch merges forget correlations. Full width 900Q unchanged.
Detailed scanner, splicer, patch plan, per-panel logs and CSVs in separate research archive GVQCC_316k_Cyclotomic_CRT_Affine_Rank_Research.zip, SHA256 9587fe1346b1c90bef087f9ba7b9be07478f8472370d7d1028998f3441b74d19. Those files are not all in this branch. No raw fixture, full KMB, main change or submission. Lean, native KickMix, official 102400 not run.