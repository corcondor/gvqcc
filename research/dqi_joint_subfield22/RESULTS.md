# Joint GF8/GF16 exact-support gauge and compact classical selector

Research only, based on #371 (900Q, 317992 static paid). GF8 and GF16 are subfields of GF4096. Their fixed-point intersection is GF2; the union gives 22 available anchors. The added 14 anchors are fixed before any test; evaluate support exactly on all 4025 rows, strict improvement only. Compact the selector by accumulating the best slope and reconstructing the affine intercept at the end of each anchored search, and replace the nested classical increment by a ripple update. The parent selector is located at instruction 391395508, scope 692730; all nine operation columns were matched exactly before replacement.

| version | ops | static paid |
| --- | ---: | ---: |
| #371 | 593945289 | 317992 |
| joint 22 | 767146099 | 317992 |
| compact joint 22 | 754561593 | 317992 |

Independent full-tape C++ paired replay of joint22 vs #371:
| panel | shots | old paid | new paid | old/new union |
| --- | ---: | ---: | ---: | ---: |
| ordinary | 512 | 161845978 | 161844878 | 0/0 |
| dense | 144 | 45520580 | 45520371 | 68/68 |
| zero | 144 | 40460301 | 40460235 | 0/0 |
| Batch165 | 512 | 161864441 | 161863561 | 0/0 |

Aggregate saving 2255 executed paid. Dense syndrome 68 and phase 34 both unchanged in count, two changed phase bits on inherited failing lanes; no new union failures; quantum data and public masks unchanged. The compact rewrite was independently checked against the joint22 version on all 1312 shots: every quantum/classical bit, phase, scope state, RNG state and selected gauge agree at the cut, and all register packets and all operation columns before/after the cut are byte-identical. Thus same downstream result/paid on this panel. Compaction saves 12584506 classical instructions relative to joint22, but still adds 160616304 relative to #371. An omitted KMB counts header was detected, fixed in the writer and restored in the generated candidate before the successful equivalence check.

Raw SHA256 joint22: 8546752b856944df74d524467e6c14e5d401301a20a1329fe3126aea6fe013c1
Raw SHA256 compact: b6b998df1529e3cb0481bbe76288c03dee1142303bcf87f8c60315216349607e
Zstd SHA256 compact: e07a17322801cda25ffa02253765d9961a3c2db012d0c8fdacb307566d955aff

Source, full KMB and receipts delivered separately. CI local math and native carry only; no full native replay of this candidate, no official scoring run. Mean ordinary paid 316103.27734375, still +14.115234375 against unrepaired adopted Gray128. Not submission-ready. #376 cubic reports 429 saved vs #371; our 2255 vs #371 is a larger measured aggregate on the matched fixtures, not a direct binary comparison. #373 668-paid residual component has no proven full-circuit replacement seam; do not add nominal savings. Conservative width audit found 4649 intervals without any proved affine relation, so no valid width reduction. q548 is an empirical zero-syndrome flag across three 64-lane synthetic panels at 420682099..422116711, not a universal flag or phase equivalence proof. No repair deletion.

The new Lean audit accepts only standard foundational axioms (propext/Classical.choice/Quot.sound), rather than incorrectly rejecting #366 onehot_disjoint. This addresses its CI audit policy failure, not a failed mathematical proof. Local proofs do not establish global decoder correctness.
