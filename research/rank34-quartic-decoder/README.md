# GVQCC degree-34 to degree-35: 17 quartic CRT slots (RESEARCH, NOT ADOPTED)

This is an independent CPU reference decoder and component arithmetic, not a complete DQI KMB. No Native KickMix or official two-salt PASS, no competition submission or merge. Do not submit this research code as a full circuit.

## Exact CPU algorithm
Input: only the 70 GF(4096) syndrome words. Use 17 distinct monic irreducible quartics with product U of degree 68. For F(X)=sum e_j*x_j/(X+x_j), write U F=G+N/L with G the polynomial part. G and the first two Laurent coefficients of N/L are linear in the original 70 words. Impose N+G L=0 mod U and those two boundary coefficients, normalize L monic with degree <=35 and deg N < deg L. Modular interpolation updates a basis four coefficients at a time, including zero-residue projective swaps. Row reduction and the two terminal equations select the minimal denominator. Since U has no base-field roots, amplitudes follow from N(x)/(x U(x)L'(x)). A competing proper fraction has cross numerator divisible by U and degree at most 67, hence zero.

The original archive contains 2817 fixed rows (2304 PR674 balanced, shot7443, 256 primary, 256 holdout) and the CPU program generates 2304 fresh balanced cases, 256 weight-35 zero-first-residue cases, and 256 weight-35 zero-boundary cases. Recorded total: 5633 cases, zero errors. The CPU source is byte-identical to that archive.

## Physical components and cost scope
Raw/CRT inverse transforms: 889Q, 343426 CNOT per direction, zero paid. GF(4096^4) product: 294 CCX into a dirty target, 34502 instructions, three disjoint 48-bit registers, no additional clean ancilla. Recorded independent CPU serialized-tape tests: 3073 transform roundtrips and 3328 multiplier cases, zero errors. Pairwise roundtrip model: 34*33*99=111078 vs 17*16*294=79968, saving 31110 in that stage only. Excludes normalization, pivots, extraction, reconstruction, phase scan and closing.

## Outstanding integration
The general 17-slot physical extractor and projective normalization are not implemented. Keeping 840 syndrome/boundary bits and a 48-bit carry leaves one work bit. Exact parent 2abc4bb8 and a compatible Native KickMix runtime were unavailable in the original experiment. There is no full-circuit 285k or zero-error claim.

## Reproduce
Compile with GNU C++20. The archived fixed.bin contains 2817 little-endian rows of 4167 uint16 words (70 syndrome, 4095 masks, expected phase, weight). It is not included in this Git source snapshot; use the original GVQCC_rank34_quartic_RESEARCH_NOT_ADOPTED.zip. Original artifact checksums are recorded in SHA256SUMS.archive.txt. The README in this snapshot is edited to clarify the scope and omitted binary fixtures.

```sh
g++ -O3 -std=c++20 quartic_decoder.cpp -o quartic_decoder
./quartic_decoder fixed.bin heads.bin moduli.txt
```

Upstream rank-42 tensor, gate and KMB helpers are reused with Apache-2.0 license and attribution. Historical source: https://github.com/corcondor/gvqcc/pull/678 and https://github.com/corcondor/gvqcc/pull/674 .
