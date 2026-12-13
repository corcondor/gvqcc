# InvSqrt 36Q — scale quotient / six-product synthesis (NOT ADOPTED)
2026-12-13 JST. Original builder: Syed Asad Ali; preserve upstream Apache-2.0 LICENSE and NOTICE. No submission or merge.

## Actual parent
User-provided invsqrt36_1421_4375.kmb, SHA-256 aac3cb2d1db273279a6e3478812b65b3333e8028f604414745c81d5581c7715f. 36Q, 20,703 instructions, 1,421.4375 expected paid. Original 8985/9051 map to 9071/9137 on this parent. Old-parent audit CI: https://github.com/corcondor/gvqcc/actions/runs/49067236660 (not a new candidate verifier).

## Exact scale basis
At cut 20305 of this parent, all 11 scale indicators s=floor((21-floor(log2(x)))/2) have exact free Z/CZ expansions. All 3,133,452 legal x checked by bitset replay, including measurement-history independence of the selected physical functions. E.g. s=0: q1 XOR q27; s=3: q31; s=5: q9*q25; s=7: q9 XOR q9*q25. Empty product denotes 1. Complete witness list:
```json
{"0":[[1],[27]],"1":[[9,25],[13,25]],"2":[[],[1],[27],[28],[29],[31],[9,25],[13,25]],"3":[[31]],"4":[[],[1],[9],[17],[25],[27],[29],[9,25]],"5":[[9,25]],"6":[[],[1],[17],[25],[27],[28],[29],[9,25]],"7":[[9],[9,25]],"8":[[],[1],[9],[13],[17],[27],[28],[31]],"9":[[9],[13],[31],[9,25],[13,25]],"10":[[],[1],[17],[27],[28],[29],[9,25],[13,25]]}
```
A causal classical guard on a sign correction must already be known at the selected cut.

## New six-product search
The entire [9071,9139) interval was rebuilt as an affine-frame synthesis problem. Constant-inclusive ranks: entrance 14, exit 14, joint 20, hence 6 new directions in the active model. Exact care rows 31,398 extracted from all legal inputs. The 19 unchanged spectator wires were additionally admitted as affine factors in the physical sample model (39-dimensional ambient space including constant, product rank 723). Sparse first factors (support <=2 in selected bases) and unrestricted second factors solved by kernel elimination. No claim of global lower bound: phase and expanded spectator-factor screening used 24,491 inputs. Stage counts 33,17,25,61,90,90; all 90 final spaces pass five fixed phase observation screens. Zero complete HMR cleanup.

Free cleanup remaining independent direction histogram: 1:8, 2:35, 3:38, 4:9. The eight rank-one cases modulo exit space are q25_in (4), q29_in (1), q31_in (3), all values at cut 9071, not necessarily the identically named physical wire later. Next suffix [9139,9275) adds 2,518 Z/CZ columns, rank +562 on the sample: zero complete cleanup. One-/two-column suffix intersection: 214,791 tested, 3 full-domain witnesses, all the already known source product P. Broader local quadratic intersection: zero proposals. Fair conditional phase carrier screening: 18 CCZ, 402 private HMR candidates, 418 nonzero deterministic carriers, sample rank +400; final search timed out, no result claimed.

No new full KMB or official candidate verification. No paid or score gain. The full local source+receipt ZIP is provided to the owner separately in chat; the parent binary is not republished here. Prior work consulted: #688, #689, #687, #612, #614, #615, #616. Preserve this distinction between exact scale identities and sample-screened arithmetic candidates.
