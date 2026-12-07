# Joint coefficient-dual contraction (research only, not adopted)

Compared to exact #665 P,N stage, not the owner's 315072-paid DQI. Retain Syed Asad Ali and upstream Apache-2.0 attribution. No merge or submission.

## Mathematics
P=A²+XB², N=C²+XD², B monic degree17. Split C=TOP*B+C0. The 17-node Bezoutian H is inverted on the two RHS. Convert the solutions to coefficient-dual coordinates g,h. At roots r, K(r,Y)/B(r)=(A(Y)+sqrt(r)B(Y))/(r+Y). Expansion at infinity yields, in reversed coordinates a,b (b0=1):
F=b*g+a*h mod X^17, E=b*h+X*a*g mod X^17, E0=TOP+(a*g)_16.
Replace b1map / Laurent / q_add / parity_add / Laurent return with one in-place block matrix convolution. For Lagrange ell_x and node polynomial f: X ell_x=x ell_x+lead(ell_x)f. Thus a_hi=x*a_lo+lead(ell_x)<a,f>; after contraction the correction affects exactly one corner of each cross block. At each point three products p=b*g, q=a_lo*h, r=(b+a_lo)*(g+h) give F=p+x*q, E=r+p+q. Phase uses the E,F coordinates directly with original 4095 public masks. No claim that amplitude-equivalent information has entirely disappeared. HMR/CZ repayment and rank42 multiply-add inherited. 11664 exact field tensor coefficients and 4096 rank3 cases checked, zero mismatches. FusedBack additionally applies (r+b*K)/d/b, but its zero totalization changes off-chart behavior.

## Native measurements
| tape | Q | paid | HMR | ops | ordinary phase errors per 128 | stress phase errors per 128 |
|---|---:|---:|---:|---:|---:|---:|
| #665 terminal |897|202043|85559|29645180|0|19|
| direct |897|190871|83087|28410322|0|19|
| fusedback (rejected) |897|186039|74223|28069094|0|20|

Same ordinary and stress fixtures, two seeds 37/217. Direct has identical phase and full restoration on all 512 paired executions; inherited stress errors at identical indices. FusedBack changes 13 stress phase lanes per seed: 7 new errors, 6 repaired. Not adopted. Direct actual P,N SHA 8101ffd0a2a00a31b624bd25db6965b781a4d03848fc91df68c9fc289b5ceb58. FusedBack SHA 2013ef939070bbd8617b92332a2de8549c45849a8606be4deaad2b9862a050f7.

Raw-S wiring check only: splice Direct into pinned #665 experimental Thiele prefix (not competitive). Full 897Q, 613127 paid, 47146574 ops, HMR 650183, SHA c925539d10842e9bf362e59523df45e5d387f8f66c8f59450b56479d81c4b7e1. Raw prefix and inverse still 211128 paid each. Native 64 selected regular + 64 broad inputs, two seeds each: regular 0/128 phase errors, broad 50/128 identical failing lanes to parent. All 256 raw input, scratch, public/private classical states restored. This does not establish general-input correctness or a competitive improvement.

## Reproduction
Use #665 companion sources for terminal_pivot.py and its dependencies, plus the two new emitters in this PR. The complete handoff source ZIP includes all emitter dependencies, paired/native replay scripts, tensor audit, exact splice, and receipts. Archive SHA256 68503c2730438ae3084bdd452df171e9278bd4e9516f89d000451d6be90fda2c. KMB archive for direct phase and raw-S SHA256 e02ba05e7df1736b66c75e6b945a90b15041a446c6a917fc9e3cbe959b726547. Rejected FusedBack KMB archive SHA256 3bcd689787613f22aedaab7828966dc254d84d208ad772f754d27ae1ae2f5531. Binaries and dependency bundle delivered separately. Python3.12 + pinned Native KickMix 1.0.0. No Lean or official 102400x2 executed. No new competition score, merge, or submission.
