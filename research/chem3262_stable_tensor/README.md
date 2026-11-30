# Chemistry 3262: stable-core tensor quotient and long-window factor cover

Research only; do not merge or submit. Parent #422 iter4 (commit 546b749ba891729da856046833fe4a92fae9cd7c); archive GVQCC_3262_Temporal_Quotient_Lean422_RESEARCH.zip SHA256 66f2810e26158ed0cc99a6efd14526f85c7f6acd4e510c6dc00425a3517ed557, SHA256SUMS verified. Parent official submission SHA256 408b10b002dd7dc750ee260766a166b7d7052bc8fa61b3f15f3744b098110d5a; 3262 paid/pass, 128Q, 301789 instructions, model depth 76211, official reaction depth 1441. Prior default/fresh verifier 78016 shots each PASS; not rerun here. Instructions not a Chemistry rejection criterion.

## New experiments
- Two-anchor causal joint value/phase quotient, exact formal polar-rank eligibility: all 353968 anchor pairs across 15 banks, 263 triple-product eligible sites; no first-anchor projected kernel solution. Not a general obstruction to changed controls.
- Phase-free 8/16/32 windows, ten wired banks: 5773 windows; 1913 rank deficient, 1825 equal endpoint rank. Stable-core direct exchange with full-right kernel in union of endpoints: one priority 32→8 window per bank, see exact per-window left-test counts in the receipts, no rank-exchange witness.
- Stable-core output-direction grouping and per-output polar factorization: completed 915 windows in five banks; all 915 stable controls and all cost ties (21584 total old/new paid, overlapping windows; not a circuit cost). Remaining banks not completed before timeout.
- Bank 2 joint polar peeling and minimum-weight output-basis change: original 32 paid, independent slices 113, best output-basis independent cost 83, joint peel 37 (rejected). 19867 plane checks aggregated over two variants; 35 candidate caps; search timed out after first bank, not exhaustive.
- Transient product-space cover: 10 selected 32→8 windows, 2837 sampled full-core left factors with full-right kernel; each original product span dimension 32 and dictionary remains 32 axes. No successful pivot. 
- Active-factor exhaustive low-support search: 10 windows, 64 independent active factor directions each; 64 singleton + 2016 pair-sum lefts per bank, exact entire right kernel on active 64 coordinates. 20800 total lefts, maximum projected image rank 1, no new dictionary direction. Fixed-support model only.
- Flattening rank of the concatenated output polar matrices: 64 in all 10 priority windows (Bank 2 positions 7824–10079, exact KMB SHA256 629b076d013e4dd901c26d059948cc04490acee4daa9d5d6e2497cfa21610759). Thus every representation as weighted products of affine forms in a formally independent stable chart needs >=32 products. This does not prove a lower bound for the reachable-care quotient or arbitrary nonlinear intermediates.
- Bank 2 actual 2438 forward/backward rows: full quadratic pair-product dictionary on 64 active factors has 2016 columns and rank 833 modulo affine core. Removing each of the 32 original paired factor directions in turn leaves rank 809 and an output residual of rank 1. This rules out only those coordinate deletions, not general rotated subspaces.
- Two complete reserialized families (stable_test, cover_test) are byte-identical to parent across all 15 KMBs and NPZ. Independent interpreter: 36570 transitions, 3671628 phase-address checks, no errors. No new paid reduction, no new official KickMix or score, no arbitrary-target correctness proof.

## Architecture and bound
Let C=A intersect B be the stable affine core of the input/output endpoint spans. A product with controls in C can update a dirty target in the quotient, with C preserved and CNOT conjugation implementing arbitrary output fanout. Grouping all products by their output direction gives a vector-valued quadratic map in the formal C coordinates. Its stacked polar flattening has rows in the span of two factor vectors per product, so rank<=2m. This explains the 32→8 gap and rules out wasting time merely changing formal output basis or decomposing the same tensor. The actual 2438-row relation ideal is nontrivial: future work must vary the quadratic representative modulo that ideal (rotated active subspaces, external residue cancellation, or nonquadratic intermediate variables), not assume the formal 32 lower bound applies to the reachable function. Phase-free window restriction is essential.

## Reproduction
Owner chat attachment GVQCC_422_Stable_Tensor_Quotient_RESEARCH.zip, SHA256 4d56c820a57a9e70f402ed1c6cf1aa92dc6e1566b905e0aa6b5fe0e67d614869. Exact executed sources and receipts, no raw KMB or NPZ. Extract #422 iter4 separately; Python 3.13 + NumPy. Unchanged helper source retains upstream attribution.
```sh
python multi_anchor.py /path/to/iter4 multi_anchor.json
python stable_exchange.py /path/to/iter4 stable_test --budget 1 --banks 2 3 4 6 8 9 10 12 13 14
python tensor_window.py /path/to/iter4 tensor_test --banks 2 3 4 6 8
python polar_share.py /path/to/iter4 polar_test --budget 1 --banks 2
python product_cover.py /path/to/iter4 cover_test --budget 1 --banks 2 3 4 6 8 9 10 12 13 14
python care_ideal.py /path/to/iter4 cover_test/cover.json care_ideal.json --limit 32 --banks 2
python active_kernel.py /path/to/iter4 cover_test/cover.json active_kernel_all.json --banks 2 3 4 6 8 9 10 12 13 14 --weight 2
```
The two timeout-limited commands are narrowed to the completed banks above. flattening_minors.json contains 10 concrete 64x64 packed minors with row/column selectors. StableTensor.lean proves the shared factor span law, generator count bound conditional on the ordinary rank inequality, fanout/pivot identities, and Bank 2 packed-minor computation. The extraction and general elimination algorithm correctness are not themselves Lean formalized. Strict CI requires actual success before any PASS claim.

## References
- Amy and Lunderville, Linear and Non-linear Relational Analyses for Quantum Program Optimization (POPL 2025), https://doi.org/10.1145/3704873 — move beyond formal linear relations to reachable polynomial ideals.
- Meuli, Soeken and De Micheli, Xor-And-Inverter Graphs for Quantum Compilation (2022), https://doi.org/10.1038/s41534-021-00514-y — multiplicative structure and reversible compilation.
- Boyar, Peralta and Pochuev, On the multiplicative complexity of Boolean functions over AND/XOR/1 (2000), https://doi.org/10.1016/S0304-3975(99)00182-6 — distinguish multiplicative complexity from output dimension.
- #422/#424/#426 negative results; #425 is DQI only and not a chemistry donor.

No main/adoption/submission changes. Preserve #422 baseline until actual paid/official cost gain.
