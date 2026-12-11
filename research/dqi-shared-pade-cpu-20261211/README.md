# Shared Padé decoder — CPU research only

Single projective extended-Euclid state from all 70 syndromes; shared numerator and denominator row operations; no D34/D35 selection, root enumeration, amplitude list or per-root Forney inverse. The reciprocal series is shared by the public-mask block reductions and terminal covector. The terminal product/remainder is transposed into a contraction on the existing numerator state.

Reproduce:
```sh
g++ -std=c++20 -O3 shared_pade.cpp -o shared_pade
./shared_pade 128
```

4608 synthetic cases (128 for each weight 0..35), plus one archived weight-35 case when run with the session ZIP's known_support.txt. This file contains the exact mask and support/amplitudes from d34guard/d35-14-243.json in the 61c77130 rebuild/test archive. The syndrome was independently matched against donor_syndrome. This archived case was already corrected in 61c77130, not a new repair of that binary. The decoder does not receive support/amplitude truth.

Pairing: Tr([X^(d-1)] (V*T mod D)), where D is the squarefree true locator, V the rational numerator, and T interpolates traceDual(mask(x))/x. A separate direct raw-moment calculation is used only as a test reference.

Result: 4609 CPU tests, 0 locator, rational-state, phase or independent-pairing failures. Source SHA256 is in receipt.json. **NOT a reversible KMB, not a repair of 61c77130, no paid or width claim, no official shots.** Dynamic GF products and fixed linear arithmetic are counted separately; neither is an official paid count. Vercel snapshot quota blocked the intended environment; local Native KickMix unavailable. No submission/merge, no snapshots deleted or billing modified.
