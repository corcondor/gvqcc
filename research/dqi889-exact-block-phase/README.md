# Exact blocked quotient / shared Frobenius phase research — 2026-12-08

NOT ADOPTED. No submission or merge. 889Q, mean paid near 285k are the targets, not achieved by this experiment. The 6c5c91cb circuit was not recovered; 4ab223e4 delta source and older source fixtures were available. No new complete circuit.

For P(X)=product_i(X-x_i), S_j=sum_i e_i x_i^(j+1), d=deg P, let M interpolate trace-dual(E_i)/x_i. Exact phase = Tr(sum_(j<d) (M mod P)_j S_j). Replace long division by blocks: Q=reverse(P), B=1/Q mod t^d; q=reverse_d((reverse_d(R)*B) mod t^d); R_new=C+(q*P_low mod X^d). In characteristic 2 compute B_(2k)=Q B_k^2 mod t^(2k). Two truncated products evaluated at 2d-1 distinct public field points and reconstructed via Lagrange interpolation. This is an acceleration of rootless work #438; independently implement #468-style root splitting with twelve shared Frobenius residues, then accelerate the modular-squaring ladder using a common reciprocal and the same evaluation/interpolation. No novelty claim over the literature.

Archived source-distribution primary 4096 + holdout 2048, and independent dense random mask broad 1024 with weights 0..35: all 7168 phases match for each of three C++ variants. Counts on 6144 archived inputs:
- Dense long division: 775093010 field-product calls (mean 126154.461263).
- Block evaluation incl reciprocal: 104717122 (mean 17043.802409).
- Shared trace split: 70545631 (mean 11482.036296).
- Fast split: 49025100 (mean 7979.345703).
- Forney evaluator/magnitudes: 14971453 (mean 2436.759928).
- Fast split + magnitudes: 10416.105632 mean.

All values are CPU arithmetic counts; they include some zero/constant operands not optimized away, exclude linear transforms, BM, gcd normalization/inversions, root-address lookup, restoration and measurement phase. Straight 42-CCX per product lowering is still >437k paid for the fast split+magnitudes alone, before the rest of the decoder; this is not a lower bound. Shared Frobenius residue cache up to 5040Q, not a physical 889Q schedule. No new KMB, Native KickMix, official result or Lean proof. Preserve upstream Apache-2.0 LICENSE/NOTICE and Syed Asad Ali and prior contributor attribution.

Companion tested source and receipts: GVQCC_889Q_exact_block_phase_CPU_RESEARCH.zip, SHA256 ed14c5bb9f078fc5c65c47bfdd96bad3f61da1144d05fbefee710ebe9d3af9ce, 20297 bytes, delivered separately in conversation. Do not infer new full-circuit savings from these counts.

References: https://arxiv.org/html/2408.08292v5 ; https://arxiv.org/abs/2207.11079 ; #438 #468 #672 #677.
