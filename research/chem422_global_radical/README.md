# Chemistry #422: global polar radical, certificate substitution and paired degree-drop

Research only, **no paid or official score gain**. Parent #422 final iter4, commit 546b749ba891729da856046833fe4a92fae9cd7c: actual 15 ANGLE KMBs, 3262 CCX/pass, 128Q, 301789 operations, NPZ SHA256 dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. Archived official verification is the parent's, not ours. #434 retains its fixed measurement-layer order; this experiment removes that restriction. #430 fixed measurement-free tensors and #431 coupled rank/row-lift searches are not repeated.

## Architecture and mathematical conditions

Ten wired banks, terminal 24-product measurement-closed windows. Use 16 shared coordinates + 82 HMR cache coordinates and 30 dirty output accumulators. The latter are never measured or read as nonlinear controls. Express the phase certificates and *remaining total output* in degree-two Boolean ANF in the live chart. For any quadratic F, D_d F(x) = x^T B_F d + F(d)+F(0), with polar matrix B_F. Take the intersection of all polar radicals restricted to live cache coordinates; in the alternate conservative mode require each pending product control to be invariant.

For d in the intersection, let b be the vector of constant derivatives of the remaining measurement certificates. Choose a removed row lambda with lambda(d)=1 and lambda(b)=0 (possible when b != d, for nonzero d). Choose a pivot j in d and retain r_i=x_i+d_i x_j. The removed row is x_j+k, with k either zero or another retained coordinate. Its certificate P_lambda is invariant along d and can be evaluated on the section x_j=0. Physically reframe, measure the removed row, repay with P_lambda, and substitute x_j=P_lambda+k in every remaining certificate and output polynomial. This handles nonzero constant derivative, not merely invariance of each original measured factor. The only phase gates in this implementation are conditional Z/CZ/constant phase; no additional CCZ. Normalize factor planes modulo affine corrections, merge equal planes and common-factor/equal-output terms. Verify exact ANF equality of the output polynomials after every transformation. Select the lowest paid plan, then early erasures. HMR events have event-associated formal coins, not the original RNG order.

Second architecture: permit nonconstant derivative in a single-coordinate substitution F_new=F|x_j=0 + (D_j F)*P_j. Check exact cancellation of every cubic monomial in every remaining phase and output polynomial; reject any paid increase. Third architecture: simultaneously substitute two independent certificates, cancelling cubic/quartic terms across both cofactors and their cross term. The latter is a limited screen at initial cuts, not a compiled replacement unless a paid witness exists.

## Executed results

| Metric | Global polar | Single-coordinate degree drop |
|---|---:|---:|
| Schedule trials | 38 | 10 |
| Compiled wired windows | 10 | 10 |
| Window CCX (total) | 240 | 240 |
| Full 15-bank paid | 3262 | 3262 |
| ANGLE width | 128 | 128 |
| Ops (not score objective) | 511090 | 508743 |
| Early HMR before last paid | 267 | 246 |
| Independent transitions | 36570 | 36570 |
| HMR phase/address checks | 3671628 | 3671628 |
| Parent-relative checks | 39008 address/tag rows x 30 affine target variables per modified bank | same |
| Mismatches | 0 | 0 |

Global polar: 10283 direction tests across trials; 690 selected erasure directions had multiple nonzero coordinates (NOT 690 mixed measured rows), 6 selected erasures had nonzero constant phase derivative, zero selected output-compensation cases. No new paid reduction. Single-coordinate substitution: 48725 candidates, 44711 rejected by phase cubic residue, 2317 by output cubic residue, 1697 degree-closed, two selected erasures with nonconstant phase derivative (bank 14), zero selected with nonconstant output derivative. 1200 sampled independent two-certificate pairs across the ten initial cuts: 1177 have a cubic remainder in at least one single substitution; 23 phase-closed after joint substitution; zero output-closed. No pair replacement. These finite constrained results are not a general lower bound.

Two actual serialized complete 15-loader families independently replayed. Both preserve the parent on 39008 independent address/tag rows with 30 symbolic affine target coordinates per modified bank; the parent's five-tag/arbitrary-target defect is not repaired. No official KickMix rerun in this environment. No changes to main, adopted files, competition submission. Do not claim score gain.

## Reproduction

Full executable source and both serialized families in owner companion GVQCC_Chem422_GlobalRadical_DegreeDrop_RESEARCH.zip, SHA256 48282a5d54084b56aa8fb14f1d94481732ea902e5796da91f30d4f65e337e454, 1663455 bytes; original license and notices retained. NPZ not included. Use original pinned #422 iter4 KMB/NPZ with Python 3 + NumPy. Source pins:
- derivative_compile.py 024416d4936d1fdd73576fca56a0ff13c0cc6fd4a3df3e8002ccce0031c36d8f
- degree_drop.py b559a91f6eb4c7d25ed5c38e92dddaad2d81f03232c6a63d66b576bc2cb81d9c
- pair_degree.py b9910ead9653ab31d1ff92395b7dd4ba0e46aa449847855b90aa544968d6ffd3
- combine.py 2da619911c91bb346a2d3fcec81396e1d122cf4f6605e2423d00924f8bd17a3a

From extracted root:
    python derivative_compile.py "$P" run234 --trials 8 --banks 2 3 4
    for k in 6 8 9 10 12 13 14; do python derivative_compile.py "$P" "b$k" --trials 2 --banks "$k"; done
    for k in 2 3 4 6 8 9 10 12 13 14; do python degree_drop.py "$P" "degree$k" --trials 1 --banks "$k"; done
    python pair_degree.py "$P" pair_degree.json --limit 120
    python combine.py "$P" run234 combined_radical combined_degree
    python relative.py "$P" combined_radical combined_relative.json
    python relative.py "$P" combined_degree degree_relative.json
    python verify_native_extended.py combined_radical --npz "$P/submission.npz" --out radical_verify.json
    python verify_native_extended.py combined_degree --npz "$P/submission.npz" --out degree_verify.json

Lean 4.35.0 checks general list-of-affine-products derivative, radical constant, cofactor substitution, phase cancellation and cost budget. It does not formally verify the bitset ANF compiler or full KMB semantics.

## Updated DQI baseline and next work

Latest reviewed #428 complete DQI: 900Q / 317958 static / 498950325 ops, ordinary mean 316088.28125, fresh 316104.349609375, raw SHA256 91bfab5a9af314881f92547f848895b20e382eb8aecf9e2da3f150bf599a3890. Reproduction sources and original receipts recovered; matching raw #428 tape not recovered in this session. No new DQI binary or experiment. #432 27930-paid donor and #435 895Q 37913-paid CRT module are not raw-S splices; do not add donor savings to #428. Follow AGENTS.md and preserve the 316k lineage.

Next distinct step: jointly synthesize multiple nonlinear carriers in the ideal generated by cache certificate equations, allowing high-degree cancellation, rather than another fixed radical walk. Only accept a full serialized lower-paid circuit with the required correctness and official verification.

## Literature consulted

- Meuli, Soeken, De Micheli, *Xor-And-Inverter Graphs for Quantum Compilation*, npj QI 8,7 (2022), https://doi.org/10.1038/s41534-021-00514-y — separate multiplicative complexity from reversible lifetime/compiler choices.
- Kornerup, Sadun, Soloveichik, *Tight Bounds on the Spooky Pebble Game: Recycling Qubits with Measurements*, Quantum 9,1636 (2025), https://doi.org/10.22331/q-2025-02-18-1636 — measurement-based space reclamation.
- Lee, Lee, Jeong, *Optimal (Parallel) Spooky Pebbling on Binary Trees*, arXiv:2610.09434 (Oct 2026 preprint), https://arxiv.org/abs/2610.09434 — block cleanup rather than repeated recomputation; motivates our independent-pair substitution. Their result is on tree DAGs, not a proof of savings on Chemistry.

Attribution: original builder Syed Asad Ali (Apache-2.0), chemistry lineage maoxin123 / Team ThemBones and goodpjw2008; inherited #422/#434 sources with notices. No raw angle table or binary uploaded to GitHub.
