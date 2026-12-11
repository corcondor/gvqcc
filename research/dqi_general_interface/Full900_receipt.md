# Whole 900Q raw-S variable-degree oracle — NOT ADOPTED

This is an independent complete physical circuit, not a splice into the latest 315072-paid decoder. It applies the #661 obstruction by retaining all 70 raw syndrome words reversibly and avoiding fixed Euclidean degree assumptions. It uses the earlier selftag-monic reciprocal continuation, padded monic locator, and direct totalized derivative ratio. It does NOT implement the #655 optimized inverse-free fixed-degree stage or invert #647's lossy quotient.

Layout: 840 input + 35 reversible valuation boundary flags + 25 scratch = 900 qubits. All gates are emitted from a deterministic circuit generator; no host-selected branch, external checkpoints, or supplied locator. Raw-S -> packed reciprocal continuation -> monic D,N -> scan every nonzero GF(4096) point -> inverse synthesis -> inverse pack.

Physical KMB SHA256: `551a513569e5d2786f2b30c5ddd046acc79d979f6661e46ac9cf21fb64024a84` (3,224,846,935 bytes). Ops 261753462, CCX 219378142, classically conditioned CCZ 589680, HMR 0. Private classical bits 1 (plus 49140 public mask bits).

| Boundary | Cumulative ops | Cumulative CCX |
|---|---:|---:|
| pack | 50877280 | 47908296 |
| synthesis | 113439311 | 107535101 |
| phase scan | 148314151 | 111843041 |
| inverse synthesis | 210876182 | 171469846 |
| inverse pack | 261753462 | 219378142 |

128 deterministic legal inputs: all weights 0..35, #661 collision A/B, X^35+1 subgroup roots, forced leading-coefficient cancellations, random additional cases. Independent mmap KMB parser/replay: 0 restore, scratch, phase, public mask, private bit errors. Native KickMix complete stream replay (8M-op successive column slices into ONE simulator without resetting): 128 shots, 0 restore/scratch/phase/mask errors. Total native paid 28118167051, mean 219673180.0859375. Native result agrees exactly with independent executed paid count. Full tape split only for memory, no input-conditioned skipping. This is ~697.2x the stated 315072 baseline; rejected for adoption. No official score, no official salts, no full compiler Lean proof. #661 boundary Lean CI succeeded at run 47796833509.

Reproducible C++ generator, compact tower coordinates, independent KMB replay, deterministic fixture generator, native streaming harness, logs and receipts are in the separate source bundle `GVQCC_FULL_900Q_GENERAL_INPUT_NOT_ADOPTED.tar.gz` (SHA256 `a0ef4874ce402e776377c069eee5e3c0535ebf432f5ab0fe92409513673d0385`) delivered in the conversation. This commit records the receipt; the source archive and multi-GB raw KMB are not committed here. No merge or competition submission.
