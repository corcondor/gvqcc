# QV2 889Q moving derivative-anchor + full-domain gauge

Research only. Not a contest submission or adoption. This is the Matt Liston QV2 m4 lineage, not Syed v12 and not the 900Q adopted lineage.

Pinned inputs:
- QV2 original: 3c03fa53dd86be8e2ea3caa5d37597d371bc49426605a57a6ae8d31adc3c2ef3
- #564: 1695ebfff38d27ad5962b0009e8225c4991379296a0ada24616e7e06f78e3c22
- #593: 9ca8455a5c47731eff0a8266e9d2466c1c495b8e7cfbcc9c6c2b7941b2ed951c
- #542 full gauge: 22ca27e02ae9f8269b438dcde88b225c6bcc74acec8c6cb063759897fae9654e

New physical moving-anchor candidate: a22cb7f9cfbfbe63898cdbdb9b9c6c0048e8ca039580c2095d76c3161cbb34c4.
Full gauge + moving anchor: 917ad451641c4d84b40a5c58faa23941a9eb9160ac0f1f9e0c2defd3a3add087.
889Q, 85,491,660 instructions, 229,563 classical bits, 333648 static paid, 65290 static HMR.

The physical compiler certifies 4026 scan cells, 3214 exact quadratic identities, 61 equalities between full parallel 64-point block sums, 14 clean hosts. Select first and last completely active block using public masks only. The old 14-host plan remains the fallback unless the new 13+1 schedule has strictly more central pivots. Merge #542 full-domain classical gauge with #593 or the moving variant using exact prefix/suffix matching, registered ABI comparison, conditional definite-assignment liveness audit, and private-bit remapping. No shots or input-specific quantum information used for compilation.

Native KickMix 1.0.0, matched independent 4096-shot weighted source-distribution fixture:
#593 332965.4025878906 -> candidate 332942.8322753906, saving 22.5703125. Zero absolute value, scratch, phase, mask errors and zero raw differences. This is not the official evaluation.
Matched diagnostic 1024: original 333236.927734375; #593 332965.22265625; fixed fused 332942.7783203125; moving fused 332942.451171875. Moving-anchor incremental saving 0.3271484375; combined gain over #593 22.771484375. Broad-weight panel retains 108 inherited value failures. Differences of phase against #593 occur only in shared restoration-failed shots; moving and fixed fused agree on all tested raw outputs.
Independent bit-packed C++ comparisons fixed fused vs moving fused: 1024 shots saving 335 paid and 165 executed HMR; fresh 2048 shots saving 553 paid and 287 executed HMR; raw value, phase and mask differences zero.
Zero-mask skip was tested and rejected (0 gain on 3072 shots); multi-anchor fixed-order capacity screen rejected as no modeled gain. Fusion increases operation count by 16,115,886 vs #593. No official reaction depth, cost, score or 102400x2 PASS claim. No merge/submission.

Lean file proves abstract degree-six parity invariance, anchor restoration, count-selection fallback and width arithmetic, not full compiler correctness. Physical certificates are checked separately. The full C++ compiler, plan, exact parent pins, test generators, logs and upstream Apache-2.0 LICENSE/NOTICE are supplied in the reproduction archive; raw multi-hundred-MB KMB not committed to GitHub.
