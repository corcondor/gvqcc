# Deferred high-monomial HMR debt — 316k v5 research, not a replacement

## Frozen v5 / concurrent PRs
Actual v5 raw SHA-256 53af3b2fc9285a3ffab0deab4f42ad822725f30c175422e0412d69fc8f355b6a, 900Q, 498765929 commands, 317958 static paid, prior 512 ordinary mean 316088.302734375. Parent remains unchanged. #418 ruled out shared affine chart rows under an independent-atom model. #415's 17 elliptic products are cost neutral, #419 fixes zero-phase at higher paid, #423's 4025 balanced forests preserve paid. #308/#310 already investigated direct residue/adjoint contraction: do not repeat as a claimed new decoder.

New actual tape diagnostic: follow 8 fixed classical histories (ordinary lanes 0..3, fresh lanes 4..7) from initial independent syndrome variables and zero scratch; normalize products of affine fingerprints over Boolean nonlinear atoms, including complement and idempotence. 128-bit fingerprints are only a screening model, not a formal certificate. All 32130 active 12-bit tests have rank 12, no phase target in their span, no symbolic nonzero scratch in the model. This is not a legal-input lower bound. No new physical paid saving on v5.

## Alternative architecture, actual local serialized KMB
Carry the high-degree HMR debt in classical coefficients indexed by the high six-bit monomial mask. Separate the desired phase from cleanup. Compute every low nonlinear monomial once (57). Use a chain cover of the first four high bits:
[3,7,15], [5,13], [9,11], [6,14], [10], [12].
At each A, extend over last two bits in order 00,10,11,01: A, A*b0, A*b0*b1, A*b1. The A*b0 product is retained for the 11 case. Erase with HMR only after last consumer; XOR its measurement result into the ledger indexed by that mask. Erase A after its final use, including chain transition. Each high nonlinear monomial is created exactly once (57). Use 57 low work lines + three streaming/accumulator lines = 60; never retain an extra chain parent during phase evaluation. After low dictionary cleanup, repay high ledger with a 3+3 monomial basis: 4+4 CCX; classically guarded Z/CZ, then free HMR/CZ cleanup. Clear private ledger bits; inverse public 12-bit Mobius transform.

Per packed root/amp slot: 57+57+8+756 = 878 paid. This is a *post-root donor*, NOT a new raw-S v5 decoder, and the root/amp seam is unproved. Prior root_qrom_anf.py from the retained-inverse archive is the identical-contract comparator. Both files actually generated and re-read by an independent C++ bit-sliced interpreter:
| metric | old | deferred |
|--|--:|--:|
| Q |900|900|
| CCX |5460|4270|
| conditional CCX |735|0|
| CCZ |26460|26460|
| static paid |31920|30730|
| expected paid |31552.5|30730|
| HMR |5460|4270|
| ops |4075208|4074222|
| classical bits |49154|49218|

Old raw SHA-256 a66ace602a89d3d36f06c06164b68e9d8497cffe3dd91603cd289ff8c54b0247.
New raw SHA-256 ee7430878926cb8cbc99725dee61080718acdb7aeb35cb9ba669f12b3c46ba9b.
Each variant: two panels (512 legal padded distinct roots with zero/all-one/onehot/random masks; 512 arbitrary root assignments covering all 4096 address words), three HMR seeds 611/977/19316. All five mismatch counters zero for 3072 executions each. Old means 31552.330078125, 31552.009765625, 31550.978515625; new all 30730. HMR schedules differ; these are same inputs and initial seed, not identical histories. No native KickMix or official score claim. No root extraction, no comparison to a full raw-S circuit, no changes to adopted/main/submission. Do not merge.

## Admission conditions
The desired phase equals sum over distinct nonzero roots of public E evaluated at root and paired with corresponding error amplitude; handle root=0 padding by zero table. Need actual v5 seam recovering these 35 pairs in a reversible 840-data-line chart (or equivalent in-place representation), preserving raw input, public masks and original phase. The existing zero-test sequence alone is not that seam. Do not add 1190 to whole DQI savings. Next seek a root-free contraction using the residue/power projection relation under legal syndrome constraints; compare full physical cost including decode, return, width, and error repair, not a theoretical subtraction. AGENTS.md remains binding.

## References / conceptual distinction
Khattar et al., Verifiable quantum advantage via optimized DQI circuits, https://arxiv.org/abs/2510.10967 ; accepted PRX 2026 https://doi.org/10.1103/2cxf-9srg : EEA and space-limited decoder architecture.
Bostan & Mori, A Simple and Fast Algorithm for Computing the N-th Term of a Linearly Recurrent Sequence, https://doi.org/10.1137/1.9781611976496.14 : recurrence contraction, not an arbitrary weighted sum at log N cost.
Coxon, Fast transforms over finite fields of characteristic two, https://arxiv.org/abs/1807.07785 : additive evaluation basis / transposition.
Gidney, Halving the cost of quantum addition, https://doi.org/10.22331/q-2018-06-18-74 : temporary AND and phase-corrected erase.
The present change is temporal chain-cover/ledger resynthesis in a packed-root phase donor, not a claim that these references already give a cheaper raw-S decoder.
Independent sources, generated KMB and exact receipts delivered in the accompanying research archive. Lean local identities and concrete 64-mask schedule/4096 split checks are not proof of parser or full decoder.
