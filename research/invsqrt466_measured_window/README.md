# Measured-window phase quotient (research only, 2026-12-01)
Exact owner-selected #466 full InvSqrt KMB, SHA256 4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd. 36Q, 1753 static paid, 1692 CCX. Reviewed #469–#473: no accepted executed-paid improvement; #469 is dead guard pruning; #473 is incomplete 35Q chart coverage. Keep #461 official reference c04bf1d0 and owner-selected #466 intact.

New experiments locally on actual source:
- Joint affine endpoint rank with 2–6 nonlinear operations and intervening HMR: 33,645 unique windows each on 4,096 and 8,192 lanes, 7,173/7,158 rank deficits, 345/330 prefix-product span fits, 330 common. These are necessary data-span conditions only. The sole common HMR-free two-gate fit (10349,10358) failed 131,072 and 262,144 independent lanes.
- Two-coordinate-cubic meet-in-middle modulo free quadratic phase and clean temporary quartic: 34 eligible returning blocks, 183,892 cubic columns, 23 hash pair hits (none passed exact solve), 1,376,677 quartic columns, no solutions. Two blocks had insufficient active lanes.
- Modified-trajectory phase gauge: 469 subsets of up to 3 deletions in measured returning blocks. 469 preserved sampled endpoint quantum and classical coordinates, but none eliminated the phase debt or admitted a 1–2 term free phase correction on tested modified cuts with the stable outer guard.
- Local Lean identities and strict CI; rank audit reproducible with this branch. The other local experiment sources are provided separately in the research ZIP. No claim of complete global lower bound, all-history proof, new candidate, official score increase, merge, or submission.
- References: Amy and Ross, arXiv:2105.13410; Yang and Yuan, arXiv:2611.02345; Jeon et al., arXiv:2609.31605. Unlike post-selected MBU, all outcomes must be supported.
Upstream Apache-2.0: Syed Asad Ali, maoxin123, Elias T.-H. Shieh and team, Mizero Lucky Gall; preserve inherited NOTICE and LICENSE.
