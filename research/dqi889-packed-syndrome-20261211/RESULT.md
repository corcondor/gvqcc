# Packed 70-symbol Padé / Euclid quotient reversal (2026-12-11 JST)
**NOT ADOPTED.** The current AGENTS.md milestone is <=889Q, mean executed paid <315000 on both official salts and zero errors. This experiment is a new raw-S design, not a repair or replacement of 61c77130. No submission/merge.

## Structural contribution
Use S=N/P, P(0)=1, 70 coefficient slots. For active precision 2q, leading valuation v<q, leading a, let U=S/(a z^v), U^-1=H+z^(v+2) S'. Retire 2(v+1) slots [0^v,a,H1,...,H(v+1)], decode the suffix, lift P=H P'+z^(v+2)N', N=a z^v P'. A permutation, descending triangular shear, and scaling implement the lift without another coefficient history. The inverse finds v in N, rescales, undoes the shear and permutation, recovers the reciprocal series and S. This builds on #303's prior scalar peel (not a claim to have invented the peel).
CPU packed raw-S -> P,N -> arbitrary public mask phase -> raw-S: 702 cases (72 random across weights 0..35 + 630 forced leading cancellation), 0 discrepancies, 663 profiles, max v=34. CPU recursion indices/valuation are not coherent quantum control.

For the half-split, avoid storing four recursive matrix polynomials. On reversed P,N pack Euclid quotients into the live 2n+1 slots; a degree drop d retires 2d words [0^(d-1),q_d,...,q_0]. Reverse quotient order and alternate scaling by g^2 and g^-2; invert terminal gcd g iff number of quotient records is odd. Because elementary Euclidean matrices are symmetric, reversal transposes the product, and the gauge leaves the monic first column entry A unchanged and yields B^-1 mod A. 2048 CPU independent Bezout and inversion-involution tests, degree 1..35, maximum gap 35, no failures.
Half-split transfer: U=(PF+N)/z^(2r), C=z^2 C', NC'=z^(2r-2) mod P. A=(z^(2r)+NC)/P implicit. T=PU/(1+CU), then normalize the gauge. 71 coefficient slots incl implicit monic scratch, 8 CPU cases exact; profile is obtained from a scalar CPU reference and inverse check uses scalar decode. Not yet a coherent variable-degree circuit.
Sparse balanced Frobenius product schedule for regular 35-peel profile: reciprocal-only field-product count 21450 -> 10792; not an executed-paid measurement. No simple addition of reductions from different circuit seams.

## Serialized physical KMB (fixed normal-index profile)
Raw SHA256: 18087805f6ab0cd2c2a88b817bb0a34b72c20859e3707197cadc345cb45b9579
Zstd SHA256: fa3e4d27c73991a5670d526a6289800bfd37ffaacb669db279d41746a8adecc5
Width 889, 98,643,075 instructions, no HMR. Full 70-word raw syndrome, arbitrary public 4095 GF words, rank42 tensor, no external secret-dependent inputs or coefficient tables. Prefix builds P,N in S slots; Forney phase marks all roots by scanning all 4095 points; reverses prefix. All gates generated from a static regular profile, NOT general input correct.
Prefix 18,648,827 instructions / 575,790 paid, phase seam at 79,994,248 instructions. Forward+reverse 1,151,580 unconditional paid; phase interval 2,162,160 unconditional paid +171,990 conditional CCZ. Total unconditional 3,313,740.
Independent serialized KMB replay, fixture seed 202612111257:

| Panel | Shots | Frontier mismatches | Phase errors | Restoration / scratch / mask errors | mean paid |
|---|---:|---:|---:|---:|---:|
| Regular weight35 |64|0|0|0/0/0|3399728.281250|
| All weights |64|35|15|0/0/0|3399743.125000|
| Forced gaps |64|64|32|0/0/0|3399682.000000|

Phase interval restores the prefix state in every case. Native KickMix, official verification and new Lean execution NOT performed. Official KMB acceptance is unverified. Do not report the restricted clean panel as a general decoder or competitive improvement.

## Reproduction archive
GVQCC_889Q_PACKED_SYNDROME_RESEARCH_NOT_ADOPTED.zip, SHA256 a12e496ed072fd9959df001a1e5bbbe2ed35417e5dc722c67e773ec509fb9b86, 71,868,998 bytes. Delivered in conversation, not a GitHub binary asset. Includes compressed full KMB, Python coefficient/macro compiler, C++ emitter and independent byte-stream replay, exact fixtures, manifests, LICENSE/NOTICE, all receipts incl failures.
Commands: python packed.py --random 72 --out smoke.json; python quotient_reverse.py --cases 2048 --out euclid_receipt.json; python fast_packed.py --cases 8 --cutoff 6 --out half_receipt.json; python macro.py --cutoff 20 --cases 64 --out normal20.mac; g++ -O3 -std=c++20 emit.cpp -o emit; ./emit normal20.mac regular_full.kmb; python fixtures.py; g++ -O3 -std=c++20 replay_physical.cpp -o replay_physical; ./replay_physical regular_full.kmb fixture.bin 18648827 79994248

## References and research decisions
- [#303 adaptive half-GCD](https://github.com/corcondor/gvqcc/pull/303), previously 142 explicit matrix words, not a full decoder.
- [#394 transposed balanced products](https://github.com/corcondor/gvqcc/pull/394), rank42 field tensor reused.
- [#496 inversionless BM](https://github.com/corcondor/gvqcc/pull/496), previous CPU reference. [Prior block-history study](https://github.com/corcondor/gvqcc/tree/research/dqi889-bm-block-history-20261211/research/dqi889-bm-block-history-20261211).
- [Gu et al. arXiv:2610.22367](https://arxiv.org/abs/2610.22367), reversible history reconstruction; fixed mask and wider circuit, not directly transplantable.
- [Giorgi, Grenet, Roche: Fast In-place Algorithms for Polynomial Operations](https://arxiv.org/abs/2002.10304), in-place arithmetic.
- [#655](https://github.com/corcondor/gvqcc/pull/655) half-degree Forney inverse and [#672](https://github.com/corcondor/gvqcc/pull/672) deferred projective scaling, [#669](https://github.com/corcondor/gvqcc/pull/669) and [#671](https://github.com/corcondor/gvqcc/pull/671) shared two-RHS and convolution. Most pressing: eliminate per-point division, repeated inverse computation and fixed gap assumptions. The prefix roundtrip alone exceeds 315k, so merely substituting a cheaper phase scan cannot meet target. No claim this architecture has a proven route to budget. Do not repeat the high-cost complete scan as a candidate.
