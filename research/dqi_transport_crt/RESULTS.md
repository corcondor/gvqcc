# Generalized discrete transport / repeated-root CRT / Toeplitz fusion

Research only. Parent #361 raw KMB SHA256 82788dc9dc99c2e4ab62e08d44dce1879f4fe89abb1f0a5555c1565ef2085146.
New full 900Q raw KMB SHA256 c0db072879e427c9b9ec44454b6f6cdd5fcef29b69a107cd13c8b45e85cc795b; zstd SHA256 f7826d130bd63ace1cd5447bb33125a15459641b8067f2c684d554a178ea5f41. Prefix unchanged to instruction 581744053; old 54-paid suffix replaced with 46-paid suffix. 318030 -> 318022 static paid; 581854676 -> 581837246 instructions; 846970 classical bits. 900Q maintained.

## Algebra

K=GF(4096), modulus 0x1053, G=X^2+1301X+2602. Descending sparse G(E)^2 filter (Frobenius coefficients 1598,2219), then E+1 on residual, preserving v=G(E)^2 S_0. Remove constant mode from first four words by multiplication by 1/G(1)^2=2025. Apply G(E) to words 2,3, giving a,b in K^2 and v in K, with y in K^65. Invert all elementary shears in reverse order. G^2 ghost has v=y=0; G(X)(X+1) ghost has b=y=0. The chart is exact even with repeated/shared factors. One direction 6160 CX vs previous 9951. 840 basis-vector checks.

48-bit systematic projection h=(a+L_a v,b+L_b v)+T y. L_a uniform K^2; L_b first nonzero of two independent uniform K^2 draws, fallback fixed nonzero if both zero. T independent binary Toeplitz 48x780. Pure cubic or quartic ghost exactly detected; mixed v!=0,y=0 at most one pair of coefficients cancels, probability <=2^-48+2^-71 (maximum L_b atom <=2^-24+2*2^-48); y!=0 collision <=2^-48. 899 fresh HMR seed bits, no postselection. Fixed input / independent uniform fresh bits; not an operator-norm guarantee or full decoder proof. 48-bit bound weaker than #361 56-bit. The observed dense error residuals have degrees 4,8,12,20,24,28,31,32 (four each), 35 (36). Several have only even coefficients; their actual factors are not established to equal G. Do not claim the chart repairs lost data.

## Actual whole-circuit comparison, same four input panels and original C++ seeds

| Panel | shots | #361 paid | new paid | errors (restoration/phase/dirty/mask/union) |
|---|---:|---:|---:|---|
| ordinary |512|161851258|161849146|0/0/0/0/0|
| batch165 |512|161869323|161867291|0/0/0/0/0|
| dense |144|45521998|45521422|68/37/0/0/68|
| zero |144|40461672|40461128|0/0/0/0/0|
| total |1312|409704251|409698987|68/37/0/0/68|

Fresh-seed repeat: ordinary 161857557; batch165 161877582; dense 45510764 (68/42/0/0/68); zero 40450928. Other categories zero. Native KickMix 1.0.0 full KMB chunked round-trip 32 shots (16 zero,8 ordinary,8 batch165 including lane381) all zero errors, 10118823 executed paid. Actual 900Q local suffix KMB 46 paid, 93193 operations, 3072 native shots across six families: zero/quadratic/cubic/quartic/mixed/arbitrary all 0 errors. Local KMB SHA256 92ef2919b2d528830986eac11c2e6f5a6c0425a7a9d318e6733d7e9fefb94148.

## Degree-five transported residual oracle (separate local KMB)

For deg A,B,C,D <=16, R=AB+CD has deg <=32. Uniform alpha in GF(4096^5), theta^5=2 irreducible (Frobenius orbit of theta length 5), characteristic polynomial of alpha via conjugates, degree-five reversible remainder transport, exact Toom9 interpolation, two products with nine rank42 base-field multiplications each, direct projection/transpose repayment, 55-bit Toeplitz guard. 2*9*42+77=833 paid, 900Q, 2213220 instructions. Fixed nonzero R false positive <=32/2^60+2^-55=2^-54. 512 native tests (256 zero,256 nonzero) all clean. Raw local KMB SHA256 da97ce39a0bb10508962e57f3ea509b4c48f75b9f3d7aa4005f5d80f60fb4979. Not physically spliced. #364 has lower paid (746 at 900Q) with bound 2^-56+2^-54; prefer it if paid dominates, 833 is a confidence-priority comparison.

## Other parallel results

#363/#365/#366 overlap #358 phase and/or selector; #366 stronger reachable-guard pooling offers possible 18 further static saving but no new splice in this PR. #357/#360 selector objectives overlap; 16-anchor joint reference support gains 188/163/50/20 vs #358 115/106/31/15, not executed paid or a physical splice. #367 preloss24 still retains 68 dense errors; #368 width loan only local. No additive claimed savings. Full candidate still +28 paid vs unrepaired adopted 317994; dense restoration unresolved; no official score, no merge/submission. Lean declarations are local identities, CI pending. Source/fixtures and full compressed KMB supplied separately in conversation archive.
