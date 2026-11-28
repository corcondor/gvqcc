# Gray128: exact first-pole collision and zero-paid boundary-shift experiment

Exact parent SHA256 a2f2432bd59e210a7e5656d885255bb062a8ca341db46975665f67ce9d5d92b2. Research only. No new accepted complete KMB or official score.

Two independent legal weight-35 inputs with identical public masks and matched HMR coins collide in all 900 quantum computational values and all classical registers by gate 391281000. Verified 256 pairs on the actual serialized Gray128 tape. Distinct initial syndromes require distinct restored outputs; any deterministic continuation on these identical data/classical states cannot restore both. A global phase difference cannot restore a missing computational value. This is not a claim that a 24-bit tag is necessary on every legal input: the local arbitrary-word consuming product has a 24-bit kernel, whereas the legal two-input collision only proves a nontrivial distinction must survive.

Boundary-shift experiment: fixed physical root x=1, amplitude e=1. S_j -> S_j+1 for j=1..70. Run exact full Gray128, undo the 70 X operations, repay phase by the public mask E[0] bit0. No new quantum wires or paid gates; actual replay of serialized tape with virtual boundary operations (not a new serialized full KMB). Pad choice fixed independently of verifier data.

Matched batch 165: 512 shots, paid 161832750 both before and after. Previously failing lane 84861 (batch-local 381) now has all four error counters zero, but six other shots have phase errors. Reject unconditional pad.
Independent first-pole panel:
- w18..34: 1736/1736 clean.
- w35: 312 shots, 1 value error and 165 phase errors, 165 union errors.
- regular: 512 shots, 15 phase errors.
Thus no claim of a full-domain or cost-neutral conditional implementation.

Additional Exact8 diagnostics: external quadratic pad with classical shadow has 998 phase failures / 2048 forced inputs; +138 CCX forward-only zero-safe injection leaves 2048/2048 forced restoration failures. Affine recovery of the old measured word from the patched state fits before cut 112525419, but not later (train inconsistencies and all 1024 held-out forced inputs fail at cut 112700000). Do not transplant #345's suffix-only local repair without a proven live tag.

Next admissible target: a reversible, degree-aware first-node projective chart with a nonzero-denominator orientation and preservation of the discarded residual, rather than choosing charts by verification samples. Physical-pad identity gives a restricted-domain reference at no paid increment; coherent weight admission and invertible tagging at 900Q remain unimplemented. Reproduction archive Gray128_ZeroPaid_FirstPole_Audit.zip supplied separately. No main merge or Kaggle submission.
