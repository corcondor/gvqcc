# UPA35 V8 — joint Frobenius, research only

Parent UPA35 V7 raw SHA256: 9768065aece581cf6b1374b0d6f458a0e47f8c1b26486018a8082a8e3bc2a9ae.
V8 raw SHA256: 06b2c20b0760a3f46b8ade5b23bea06c04734a6bae283929c5ff916f40504df8.

| Full serialized KMB | V7 | V8 |
|---|---:|---:|
| Quantum width | 895 | 895 |
| Paid (static and executed) | 3386665 | 3333037 |
| CCX | 2930545 | 2876917 |
| CSWAP | 456120 | 456120 |
| CCZ | 0 | 0 |
| Instructions | 190182737 | 172926665 |
| HMR | 2768519 | 2714867 |

Full independent C++ replay: 576 synthetic + 2880 PR303 saved + 1024 usual + 1024 Batch165 + 288 dense + 288 zero = 6080 executions. No value, phase, workspace or classical-bit mismatches. Inputs may overlap between panels. Not official ABI / Native KickMix / official 102400 verification; no Lean kernel or official score improvement claimed.

## Physical change

For the triangular power maps U -> U^(1+k), k=2,4,16, group coefficients of U_i U_j^k into transposed interpolation rectangles. A rectangle of h outputs and l summands requires l+h-1 field products instead of h*l. Where two evaluation forms overlap, replace pivot x_p by a=sum a_i*x_i. With r=b_p/a_p, b=r*a+sum_(i!=p)(b_i+r*a_i)*x_i in characteristic two. Select a second nonzero pivot or reject the three-output rectangle. Undo both linear moves and repay HMR by the transposed output weights. 822 two-output and 318 three-output rectangles selected by dynamic programming across the full generator. Same quantum width, 12 more classical scratch bits (49165->49177), zero-padded in replay, checked reset. Exact, not probabilistic.

Related research #303, #326, #329, #333, #308. This patch physically changes the Frobenius reciprocal inner loop, not the full balanced Half-GCD recursion or the CRT solver. V8 remains ~10.55x the 316070 paid target. V3Joint is comparison only, not a parent.

## Reproduction

Apply patch.py from this directory in the separately distributed UPA35 V7 source directory containing build7.cpp, replay.cpp, next.cpp, unified.cpp, tower6.inc, native.hpp. The parent source build7.cpp SHA256 is fbd3fc518049a573dc5bb68f7898882ce5c6bf8316724ec5dfa4d206cd24b52f. Generated build8.cpp SHA256 8a26c1eebcb6b08522a53648c935dfab2fce8a647d8da9a407b4dbd605e1e046.

    python patch.py
    g++ -O3 -std=c++17 build8.cpp -o build8
    g++ -O3 -std=c++17 -march=native replay8.cpp -o replay8
    ./build8 full 35 rebuilt.kmb
    sha256sum rebuilt.kmb
    ./build8 cases 35 synthetic.bin full
    ./replay8 rebuilt.kmb synthetic.bin

Saved input fixtures and binary are not committed to this public repository. Separate research ZIP includes pinned source, LICENSE/NOTICE, compressed KMB, receipt files, fixture hashes and conversion scripts. Do not merge or submit.