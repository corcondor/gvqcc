# Exact norm root-power and direct multiplicity — NOT ADOPTED

Follow-up to [norm-bitplane-exact](https://github.com/corcondor/gvqcc/tree/research/norm-bitplane-exact-20261210/research/norm_bitplane_exact). Original builder Syed Asad Ali, Apache-2.0; preserve LICENSE/NOTICE. No merge, adoption or Kaggle submission.

## Physical independent KMB replay
| Component | Q | Input/output bits | Scratch | Executed paid | HMR | Ops | Raw SHA256 |
|---|---:|---:|---:|---:|---:|---:|---|
| power5 | 889 | 420/420 | 48 | 5880 | 1260 | 2436285 | e2d19e580d407da9fd4fd65f9995699f090659df9bc6502969bcb1777eafac0d |
| power13 | 889 | 420/210 | 156 | 17640 | 4620 | 5726533 | 61edd6bd62a2e9e97ee21041115dec3f9d884934460862debfb078d9ac7dc014 |
| direct209 | 889 | 210/378 | 209 | 13167 | 13167 | 241609 | 0ff29d77c68fe693933d8f3be3b532db9c8f4570f33399e2dc520e39ae2198a2 |
| direct49 | 889 | 210/378 | 49 | 23247 | 23247 | 271849 | 252333af73413393307eeda9d82bef910b622bcbf60446b311d25fde780d8423 |

Power stages: 144 inputs x2 independent measurement seeds each, zero data/output/workspace/phase/private errors. Direct classifiers: 2684 inputs x2 seeds each, zero errors. Public bits are untouched. Independent serialized KMB interpreter, NOT Native KickMix. No new Lean execution or official score. All four are components, not an integrated raw-DQI KMB.

For odd d dividing 4095, P^[d](y)=product(P(z):z^d=y). 35 fixed distinct y in the d-th power image determine padded monic degree-35 P^[d]. Use d=5,13; composition yields P^[65]. 140 and 420 variable field products, each rank42; final product directly accumulates into interpolation coefficients. HMR repays using conditional CZ. 144 basis product checks. Separate paid total 23520 is not an integrated measurement: preserving P420, intermediate H420 and G210 already requires 1050 live bits before scratch.

Given G in GF64, Taylor shift by u is linear. The count bit j is XOR over k divisible by 2^j of [first k Taylor coefficients vanish]. A 209-product prefix chain, or 43 checkpoints + 6 transient wires, outputs exact multiplicities 0..35 without supplied bitplane polynomials, GCD or square-root preprocessing. Its paid is not directly comparable with the earlier 1890-paid *supplied-bitplanes* classifier.

## Weighted raw-S CPU path
BM obtains P from S_1..S_70; G follows from root-power transform. P_u=gcd(P,X^65+u); R is the polynomial part of P times the syndrome Laurent series. Q_u=P/P_u, R_u=(R mod P_u)*(Q_u^(-1) mod P_u) mod P_u. Public mask polynomial F_u(x)=t_x/x on the 65-point fiber, phase contribution Tr([X^(deg P_u-1)](R_u F_u mod P_u)). Supports and amplitudes are not supplied. 288 cases including 136 S1 cancellations, all correct. Use six independent GF64 trace forms to partition active norm classes, skip splitting single-class input. Same-input nontrivial GF product calls in the factor stage: 5796.6944 full independent GCD -> 3624.2292 sequential -> 2785.7500 adaptive; inverse calls 178.6840 -> 111.2535 -> 40.4236. CPU only; not paid. Quantum-data-dependent adaptive branching is not classical control.

## Reproduction
Companion delivered separately: GVQCC_norm_rootpower_direct_RESEARCH.zip SHA256 f57e61ab6c364c43356575122c806f92e98ba23ba7d0b6a5af0109999d31e4ce (four actual KMBs, generators, independent replay, raw CPU receipts, upstream notices). Source-only archive GVQCC_norm_rootpower_direct_SOURCE.zip SHA256 d794afa8aa95a4c9005a08f4c80fc5f5ad9a55c63e7d465b712df72a1f950ae0. The archives are not committed here. No existing <=285k parent splice, no full raw-S reversible decoder, no official 102400x2; width and coherent scheduling remain unresolved. Do not treat these component results as a score gain.
