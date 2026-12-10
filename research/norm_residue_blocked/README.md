# Norm residue / blocked in-place DQI research (2026-12-10)

Research only; NOT ADOPTED. This is a new component architecture, not a complete DQI candidate or a score update. No Kaggle submission or merge.

## Architecture

For a supplied monic degree-35 locator P with nonzero constant coefficient, replace explicit norm-polynomial materialization by arithmetic in GF(4096)[X]/(P), using Z = X^65 mod P. For the reversed locator F(T) = T^35 P(1/T), its reciprocal Q satisfies Q = F Q^2 mod T^31 in characteristic two. A blocked triangular Toeplitz middle-product computation and direct accumulation replace 30 successive multiply-by-X updates. The in-place weighted numerator action V -> X^65 V mod P preserves the live locator bank and needs no third clean 420-bit bank. The optimized live action uses the partition 16+16+16+17.

## Measured generated KMBs

All are 889Q (840 bank bits + 48 scratch + one untouched wire). Independent bit-packed KMB replay, two measurement histories. Not Native KickMix, Lean-verified, or official evaluator results.

| Module | Executed paid | HMR | Ops | Replay cases | Discrepancies |
|---|---:|---:|---:|---:|---:|
| Sequential norm residue | 44492 | 608 | 1430002 | 416 | 0 |
| Blocked norm residue | 10514 | 608 | 1961125 | 416 | 0 |
| Blocked roundtrip | 21028 | 1216 | 3922248 | 416 | 0 |
| Live weighted action | 26894 | 1028 | 4395746 | 416 | 0 |
| Optimized live weighted action | 25718 | 1028 | 4297704 | 416 | 0 |
| Optimized live roundtrip | 51436 | 2056 | 8595406 | 416 | 0 |
| Live dual-moment phase and restoration | 63784 | 2056 | 10805998 | 704 | 0 |

The phase module receives a supplied transformed mask for 35 shifted moments (S66..S100); it does NOT implement the general physical conversion of arbitrary public 4095-point masks. Module ABI uses S-register labels for supplied P,V, not raw syndrome. Degrees below 35 tested through padding by (X+1)^(35-r), not a physical syndrome-to-padding implementation.

## CPU-only general weighted syndrome algorithm

Berlekamp-Massey from raw S1..S70; quotient norm Z; relative trace Z+Z^8 to GF(8); eight buckets, GCD factorization, local public-mask interpolation and BSGS, CRT reassembly, weighted trace phase. No supplied supports or amplitudes. 288 matched weighted test inputs including 136 first-syndrome cancellations: zero errors. Another 512 CPU checks using independently replicated official input sampling, 256 per salt, pinned reference a1425a5e9c4f78b3e083df9d5971ddc9c1aac686313f12abbca7de81e4caf664: zero degree/phase errors. These are not official KMB runs.

On the 288-case CPU panel, tower partition reduced counted nontrivial multiplications from 6218.4132 to 5823.1458 relative to six trace splits (public-linear scalar operations counted separately: 510.0799); inversions increased from 85.8194 to 129.5868. No physical paid improvement is inferred.

## Reproduction

```sh
python standalone_generator.py out blocked_norm_residue_889.kmb live_opt_norm_action_889.kmb live_moment_phase_889.kmb
```

The generator checks fixed expected raw KMB SHA-256. The matching local generator reproduced these three hashes. The companion research/source archives contain independent replayer, raw receipts, CPU algorithms, mathematical certificate and Lean source. Lean source is not executed here; Native KickMix and both official 102400-shot verifiers are not run.

## Remaining physical integration

Raw syndrome-to-locator/numerator, coherent variable-degree factor/CRT scheduling, and arbitrary public mask phase must be integrated in a single full DQI KMB. Data-dependent quantum branches cannot be replaced by classical inspection. A new full candidate, official costs, and score gain have not been established.

Original upstream GVQCC builder Syed Asad Ali (syed3000), Apache-2.0. Preserve upstream LICENSE and NOTICE on redistribution.