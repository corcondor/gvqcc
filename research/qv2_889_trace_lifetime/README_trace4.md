# Four-product trace phase (research only)
Source PR #514 and exact QV2 overlay, not an official full DQI rebuild. Compare #515 fixed-profile tapes separately; #516 explicitly rejects unrestricted inputs for those tapes. Owner's official score reference remains 33.47371; no submission.

A 2+4 chart, columns [2,20,1,6,8,34], was found by enumerating left 2-dimensional subspaces and complementary charts. In the successful chart let x0..x5 be the input bits:
- p=x0*x1
- q=(x2+x4)*(x2+x3)
- r=(x4+q)*x5
- s=(x2+x3+r)*(x3+x4+x5).
The trace of the inverse is a quadratic phase in the ten available features. The phase polynomial is generated and checked in phase4.py, and concretely certified in Trace4.lean. HMR/CZ repayment in reverse order cleans the four products. For mask m, alpha(m) gives the trace pairing; normalize by alpha(m)^-1 and restore the chart. The zero mask skips all four products. All 4096 source/mask cases and all four independent HMR coefficients checked. Static CCX 6 -> 4, exact uniform expected paid 5.90625 -> 3.9375, clean scratch 6 -> 4. No assumption about source support.

The complete local 4-bank/8-bank and two-lifetime KMXs in the companion archive replayed all 4096 field inputs crossed with payload zero and all basis vectors on two independent histories. Complete local 4-bank expected paid 99.90625 -> 97.9375 (54Q); 8-bank 159.90625 -> 157.9375 (78Q); shared two-lifetime 159.90625 -> 157.9375 (78Q), independent legacy 206. Standalone exact 4096*16 histories = 65536 checks, zero errors. Native-style builder stubs in two GF64 field bases and k=0,1,2: 270336 checks total, zero errors, 24.90625 -> 22.9375 expected paid for every mode. The full open/close peak remains 18 because the opening is unchanged; the phase subroutine alone uses 10Q including 6 inputs.

Native source overlay #506/#514 pinned npclose.py, preserving k>=3. No native whole-DQI rebuild without the official kit required by upstream rebuild.py. The new code does NOT prove all 889Q call sites use the adapter, nor multiply local savings by a guessed number of calls. QV2 baseline measured Q889, 333238.013 mean T and 3 errors in Acceleratorer's independent official run; not the user's best DQI. Keep all official package members untouched until full measurement. No merge, no Kaggle submission. Apache-2.0 upstream attribution retained.
