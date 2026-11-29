# Sparse24 scope-aware affine dataflow and reverse liveness (research only)

Pinned requested source commit: e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43. Its recorded raw KMB SHA256 is d95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6 (900Q, 317980 static paid, 597209797 ops). The exact full binary was not obtainable from its 825-entry Git tree, related workflow artifacts, or accessible files. This PR DOES NOT claim to have run a modified Sparse24. The target runner enforces this SHA before emitting any candidate. No submission or merge.

## Method
Combine forward abstract interpretation (0,1,unknown), exact sparse affine supports with at most 8 atoms, and reverse classical liveness. Overflow/nonlinear updates and unequal conditional joins lose precision by generating fresh symbols; never use random fingerprints as proof of equality. Equal controls satisfy a*a=a, complementary controls a*(a+1)=0. A CCX reduces to CX when controls coincide, and a repeated CCZ variable reduces cubic to quadratic phase. Preserve ALL HMRs, their order and scope boundaries. At scope exit keep an abstract value only when both branches agree. Reverse liveness joins taken and bypass branches by union; all final classical bits including private ones are live, and all classical conditions and HMR writes are modeled. Clean auxiliary quantum lines at entry are required by the ABI; public quantum inputs are arbitrary. This does not relax the existing Toeplitz24 projection or repair preexisting decoder faults.

## Measured evidence (do not confuse with Sparse24)
On the locally available #384-family diagnostic tape, Q=900, 676733960 ops and 317992 static paid, the entire forward/backward scan completed: 607577 forward deletions plus 591369 additional dead updates = 1198946 commands, resulting predicted serialized count 675535014, static paid unchanged 317992. The scans do not prove the target-specific saving. Two attempts at full paired replay (512-lane then 64-lane) timed out; no new complete-circuit equivalence, score, or paid improvement claimed. No substitute full circuit published.

Independent local synthetic KMB generation, emitted KMB readback, and bit-packed differential execution: 24 circuits x128 exhaustive public input states x4 fresh simulated measurement seeds = 12288 comparisons, all quantum and classical state, phase and HMR count agree; no per-shot paid increase. 1238 total static ops removed across these synthetic circuits; 154728 total executed paid removed across 12288 tests. Those paid savings are artificial local test coverage, not DQI savings. KickMix and Lean CI registered separately; no CI success claimed until observed. Lean covers local laws, not the compiler or whole decoder theorem.

Latest overlap: #382's shadow liveness is a conceptual antecedent, not an additive saving. #383's q548 counterexamples and the requested commit's q412 suffix obstruction rule out shortcut flags without full evidence. #378's selector compaction and #384's 640-paid mixed-field residual kernel are not spliced here; their physical seams and combined benefits must be verified on the pinned raw tape. No lowering below 24 hash bits.

## Reproduction
`g++ -O3 -std=c++17 compact.cpp -o compact && python check.py ./compact`.
Use `python check.py ./compact --native` with KickMix 1.0.0 for SDK local comparison.
For the exact requested raw file, `./run_target.sh joint24.kmb result.kmb.zst`.
A new full-circuit paired KickMix run and independent official-sampler and stress panels are required before adoption. Do not submit.

## Follow-up
#385 directly compares to the requested Sparse24 on the same 2048 official-source shots: 316098.515625 -> 316097.6884765625, 317980 static, zero observed errors; dense restoration68 unchanged. Its selector/shadow DCE overlaps this compactor, so the 1198946 diagnostic commands cannot be added to its reported savings. Its PR contains source notes/proof, not the raw KMB. First CI run 46204444885: Lean 10 laws and independent 12288-check test passed; native fixture parsing failed on tagged classical condition operands. The second CI uses untagged conditions for the native subset and keeps tagged cases in independent tests. No new whole-target replay.
