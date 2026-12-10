# 889Q error-first candidate 62f12e8a — NOT ADOPTED

Parent def25a7d4151738846b8aeacdb1adc38e45a93cc7567f29286af9a3f62f058cd.
Candidate raw SHA256 62f12e8ab8b8a5294732c06a54d6fedbca5572526fd935570bd556a67fb7cde5.
889 qubits, 268783 classical bits, 178326442 instructions, 1535656363 raw bytes.
Compressed KMB SHA256 819dc9e56e847c864e364070b83cdb897ba83d8e7a5eb1f63d8402615e4dd938 (208187187 bytes).
Full candidate + executable reconstruction source + frozen inputs + independent replay source + receipts archive: GVQCC_889Q_62f12e8a_ERROR_FIRST_FULL_REBUILD_TESTS.zip, SHA256 ed9debedcd845f0f33618600b95be275f2f71b0647f59cd3d4743e96400e3a71, 237007239 bytes. ZIP CRC and decompressed raw hash confirmed. Binary is delivered in the conversation archive, not hosted on GitHub.

## Actual measurements

Independent serialized whole-KMB C++ bit-packed interpreter, not Native KickMix and not official verification. Parent/candidate inputs identical, measurement RNG initialization matched (not official RNG).

|panel|shots|parent raw phase errors|candidate raw phase errors|parent paid total|candidate paid total|
|---|---:|---:|---:|---:|---:|
|previous four 64-lane panels|256|19|0|72854191|85538218|
|candidate SHA-derived official-sampler inputs, 8 batches each salt|4096|306|0|1171185249|1368606480|
|structured masks and one-bit perturbations, all weights 0..35|256|54|0|36207025|37226265|

The 4096 candidate inputs break down as default 2048, paid 684306947; notebook-verification 2048, paid 684299533. All candidate restoration, workspace and public mask error counts zero. Parent structured panel has 47 syndrome-error lanes and 4 workspace-error lanes (possibly overlapping); raw phase count includes value-error lanes. Candidate zero-paid shortcut selected exactly 128 certified masks, full branch selected the other 128. Final candidate total independent tested lanes 4608. Private classical measurement outcome bits not required to be zero. Fresh Native 0, official verified shots 0, Lean not executed. No adoption or submission.

## Construction

For the binary syndrome map H, the exact shortcut is valid iff M=H^T beta, so <e,M>=<S,beta>. The prefix's existing 48288 classical mask equations are checked instruction-by-instruction to have unique highest pivots 852..49139, be shifted copies of 12 base equations, and annihilate every GF(4096) syndrome-dual basis vector for the 70 powers. Add 12 Vandermonde residual equations with pivots 840..851, so rank=48300 and kernel is exactly the 840-dimensional dual syndrome space. Uses public mask data only. Compute beta using the transposed inverse of the first 70-point Vandermonde; each phase is a conditional Z on the original syndrome wire. No paid quantum gates in the new short arm. All other masks route through the existing FULL decoder. NORMAL is also disabled because the first repair left 54 raw phase /47 syndrome /4 workspace errors on the one-bit-perturbation test. The final repair fixes these.

This is an error-first certified hybrid, not a low-cost general-support short decoder. The random mask population almost always executes the original full decoder. Mean 4096-lane paid 285933.8986816406 -> 334132.44140625. Earlier 285000 target is NOT attained; owner explicitly prioritized reducing errors in this turn. Do not claim new exact low-cost general decoder or official PASS.

## Reproduce

Parent binary is in GVQCC_889Q_def25a7d_FULL_transport_rebuild_tests_NOT_ADOPTED.zip; previous branch contains its recovery ledger and exact edit list. Verify parent SHA. Build repair.cpp with native.hpp and stream.hpp using g++ -O3 -std=c++20. Run ./repair parent.kmb candidate.kmb and verify candidate SHA above. Full source and input/measurement seed manifests included in delivered archive. The frozen actual inputs can be replayed with the included trace.cpp and trace256.cpp plus replay_all.py. Use Native KickMix 1.0.0 and the included pinned verifier in a compatible environment for genuine official evaluation. Do not use the earlier f48be539 intermediate as the final candidate.
