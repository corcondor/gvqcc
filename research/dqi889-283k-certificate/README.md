# 889Q 283k lineage: certificate-phase retirement, 2026-12-08

Research only. No main merge, no competition submission, no adoption. Keep the 285,000 expected executed-paid cap and 889Q width. This is NOT a phase-error repair. The parent is the hash-pinned 5af0e195 circuit from the user's reproduction archive, not PR674's 332k circuit. PR677 sink2/extractor cuts motivated a separate global pass; a conservative symbolic scan of the actual 5af0e195 tape found only two host moves, not adopted here. Do not repeat that scan as the main optimization.

## Actual full tape
Parent raw SHA-256: 5af0e1954fb3e870bdbc169469b370c0197853b6b4fa25979f1d3913480d2420
Parent reconstruction base: 666765a44f48f5f2029d69b42384ecc36893469b46157eb0a2f31f2ca290e74d
Candidate raw SHA-256: e3adfccf3a7efb642e188e0706cd212ee8d5006c9027207a52eb719d49b3a5c9
Candidate 889Q, 268780 classical bits, 183356844 instructions, 1580554529 bytes.
Parent 183356777 instructions. Common prefix 178270329 instructions, identical byte-level operation planes before the direct correction. The same public masks and decoder are retained.
Candidate compressed zstd SHA-256: e92d2d56708122a756b870591184722e9ef0a6df4d1d0d0ccf64d71bd1f60cec (210926849 bytes).

## Theory: flag erasure versus scratch erasure
Let f_j=f_(j-1) AND product_k(1 XOR r_(j,k)), and let f_(-1)=1. The residual certificate checks 420 bits in groups [12,12,24,48,96,192,36]. The group flag starts at zero and is always a legitimate computed predicate. Earlier residual work bits are zero when f_(j-1)=1, but may be arbitrary on rejected lanes. Thus DO NOT measure the borrowed residual bits. If L is the computed dirty ladder output, f_(j-1)*L=f_j on both admitted and rejected lanes. HMR(f_j) adds exponent m*f_j. Recompute the ladder only for the classical outcome m=1, use CZ(f_(j-1),L), undo the ladder, and restore borrowed wires. Clean first-group scratch can itself be measurement-uncomputed using the preexisting clean_and helper. Rank-one flag erasure with dirty scratch uses two ladders, with/without the bottom AND. Their difference propagates as Delta_0=c0*c1, Delta_i=Delta_(i-1)*c_(i+1). Replacing their final target flips with phase gates gives exactly the desired product, independent of all dirty values. Explicit forward/inverse schedules are required because raw reversal of HMR is invalid.

Mode 0 reproduces original delta byte-for-byte. Mode 1 clean first group; mode 2 all six remaining groups; mode 3 clean and dirty rank-one flags in coefficient calculation. All preserve width. Static paid counts and exact expected costs (conditional pushes in this standalone delta are on fair HMR outcomes, no nesting):
|mode|CCX|CCZ|conditional CCX|HMR instructions|expected paid|incremental saving|
|--:|--:|--:|--:|--:|--:|--:|
|0|8698|768|0|62|9466|0|
|1|8677|768|10|83|9440|26|
|2|8671|768|814|89|9032|408|
|3|8648|768|862|111|8985|47|
Cumulative expected delta saving 481 per executed correction arm. This is not a claim of 481 full-circuit paid saved.

## Paired independent CPU full-tape replay
First primary and holdout batches from GVQCC_889Q_f8108a0e_rebuild_and_tests(1).zip, 256 each. Common prefix measurement words are identical; original 62 lookup HMR events receive identical event-addressed random words in parent/candidate, 49 newly inserted HMR events get a separate stream. Independent bit-sliced KMB v2 simulator, not KickMix. Parent raw phase output digest exactly matches earlier Native KickMix receipts for both panels. Parent executed paid differs slightly from historical Native KickMix due to different measurement PRNG; never subtract across those streams.

|panel|parent total paid|candidate total paid|saved|parent phase errors|candidate phase errors|new q/mask/phase mismatches|
|--|--:|--:|--:|--:|--:|--|
|primary 256|72876117|72857329|18788|21|21|0/0/0|
|holdout 256|72876300|72857998|18302|11|11|0/0/0|
|combined 512|145752417|145715327|37090|32|32|0/0/0|

Means: 284672.33203125 -> 284598.94140625; 284673.046875 -> 284601.5546875. Combined -72.44140625 paid/shot. Both measured means <=285000; candidate official expectation remains unmeasured. Parent official results: default 283083.041807 with 8118 phase errors; notebook 283038.452334 with 8067 phase errors and 1 value error. Those official results apply to the parent only. No repaired decoder or official PASS claimed.

Parent historical native phase SHA-256 primary: 3e7440565f1c77b514e6de2ad084fe9704e430e1bbf7bebcb70ea49274fc3539; holdout: ea12a6164cbcd2617920159233a9062e16446a9812bddcc5599c96951edfa244. Independent CPU reproduced both.

## Reproduction
Extract user's GVQCC_889Q_5af0e195_rebuild_KickMix_receipts.zip. Use direct_opt.patch against its src/direct.cpp (patch -p0). Compile the modified source:
g++ -O3 -std=c++20 -Isrc/whole-new/compress -Isrc/whole-new/convopt -Isrc/parent282-moment/release/src/seam src/direct.cpp -o emit_opt
./emit_opt delta3.kmb 3
Use the original rebuild.py Tape and splice functions to attach delta3.kmb to the SHA-pinned raw 666765a4.kmb (see parent archive's README for restoring that parent). Verify full SHA above. Baseline delta mode0 sha a96a9fc7785d51f7853682a03fb862a85d8bea37cbd92c27157c661a0ad659c0; mode3 delta sha 3947e7d4becf4b47938b7f98286409a43bc048d568006be06f3bf4bf667a39b6.

Native KickMix 1.0.0 candidate replay not run in current environment: shipped CPython 3.12 wheel, runtime is 3.13. Lean 4.35.0 executable unavailable, new proofs not yet checked. Official candidate evaluation not run. This is a measured CPU-equivalence reduction, not an official adoption. The dense high-degree phase witness from 5af0e195 still blocks global correctness; the short path's projection phase is not a general error decoder. Next research must eliminate that semantic gap within the remaining cost cap, rather than repeatedly saving gates on the 332k branch.
