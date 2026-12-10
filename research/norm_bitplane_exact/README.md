# Exact norm multiplicity bitplanes — research, NOT ADOPTED (2026-12-10)

Based on research/arithmetic-norm-jet-20261210. Same finite field 0x1053 and native KMB ABI. Original GVQCC lineage: Syed Asad Ali (Kaggle syed3000), Apache-2.0. Preserve upstream notices. No full circuit binary is published here.

## Actual physical components
- Supplied monic padded GF64 norm polynomial G: min(c,5) in three dirty XOR output bits per norm class, 5 denotes >=5. 889Q / 963314 ops / 1827 paid / 1827 HMR / 29 scratch. SHA256 9f867b6371604a0a9e4270dc385f32abaedbf638918b7e7475f6ea17b077b24f.
- Supplied six monic padded GF64 multiplicity-bitplane polynomials (35,17,8,4,2,1 degrees): exact 0..35 count in six dirty XOR bits per class. 889Q / 366186 ops / 1890 paid / 1890 HMR / 5 scratch / 402 input bits / 378 dirty output bits. SHA256 0d9a21d806841fe0957dc69329dc12a4fe8e04d67eac3b8f7b9a6a0fe86b6cf4.
- Both actual native regenerations match local hashes. KickMix 1.0.0 each 144 shots seed 17 + 144 seed 73; zero data, target, untouched, ancilla, public-mask, private-bit, and phase errors. Separate local serialized bit-parallel replays each 288 shots, zero errors. Native session sbx_OZaYbFCFuii2dm8mC41TkxdZOosN stopped. Command cmd_2b37293335d74bf0a80e4833a51c exit 0.
- Bitplanes extracted on CPU by recursively taking B=G/gcd(G,G'), then G_next=sqrt(G/B). B contains odd-multiplicity roots; next contains floor(c/2). The 1890-paid circuit does NOT implement this nonlinear preprocessing.

## Signed moments
For r distinct nonzero roots x_k in one norm class u, given exact r and ceil(r/2) odd unweighted power sums, p_even=p_half^2 and p_-k=p_k^64/u^k. The coefficient equations sum_j e_j p_(i-j)=p_i (i,j=1..r) have invertible matrix: V W^T for Vandermonde matrices on x and x^-1. det(H)=prod_(i<j)(x_i+x_j)^2/(prod x_i)^(r-1) in char2. Local CPU solver tested 63 classes x 36 weights x 4 cases=9072, all coefficients correct. Quartic determinant identity checked on 252 cases. Raw syndrome is weighted by arbitrary nonzero amplitudes, so unweighted identities cannot be applied directly to S_k. Physical generation from raw 70 syndromes and amplitude/phase integration are not implemented.

Lean 4.35.0 command cmd_694b26f1ae1f4d2880f70e0fe5fc exit 0: digit_reconstruction, binary_factor_step, sat5_prefix_digits, hmr_local axiom-free; quartic_vandermonde uses propext, Classical.choice, Quot.sound. Local identities only, not whole-circuit proof.

No current <=285k parent splice, no full KMB, no official salts, no score gain, no adoption, merge, or competition submission. Source and detailed receipts + real component binaries in separate research archive.
