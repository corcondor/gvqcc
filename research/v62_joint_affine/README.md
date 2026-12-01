# Full v6.2 joint classical/quantum affine synthesis

Research only; no submission, adoption or main merge. Exact #428 final full KMB, not a post-CRT donor. Physically implement new global classical-affine batch synthesis and combine with concurrent #441 quantum CX compression. Read #439/#442 paired physical code and #438/#440 donor contracts; do not subtract donor paid from whole circuit.

Actual final 900Q KMB 496702928 instructions, 317958 static paid. #428 498903339 -> 497142058 (classical) -> 496702928 (quantum #441). Both newly serialized complete tapes compared all 8 archived independent C++ panels (2624 executions each), raw syndrome, phase and lane paid byte-identical to #428. Five error counters unchanged; inherited stress restoration/phase failures remain. No native or official score improvement.

## Classical compiler
All public register bits live at final boundary (49140 classical E bits). Private classical work output is not part of official oracle contract; no dead quantum ops or HMR removed. Backward liveness joins both captured-scope paths, guard reads preserved. 304646 dead writes removed. A stricter all-final-bits-live scan finds 964 dead writes. Distinguish projection on specified output from exact equality of all private classical bits. See pinned verifier Inzainos/quantum-circuit-compilation@4277c767440df9efb8a90860ae2ce47028e46ba9 verifiers/dqi/verify_submission_dqi.py. No exploitation of scoring omissions: quantum state, phase, public mask and all subsequent classical reads preserved.

Partition maximal contiguous affine classical epochs at measurement, scopes, nonlinear writes, source/target conflicts and deleted records. Express each updated target as an affine row of unchanged controls and its old value. For shared pair a,b in >=4 outputs, compute scratch=a xor b on a new private classical bit (three instructions), apply one XOR to each consumer. Reuse scratch only after overwrite. Negative signed conditions folded into constants. Recompile 114379 epochs: 13227566 ->11770931 ops (1456635 saving), 516358 shared pairs. Independent exact symbolic sparse affine check of 2892363 output forms, includes arbitrary old target values. Do not reorder quantum or HMR events. Apply #441 original hash-pinned compress.py to translated quantum interval [466810518,471375548), exact 127-frame all-basis validation, same 439130 CX reduction. Savings inside candidate-replaced phase region cannot be double-counted. Need account separately for all costs of new nonlinear connector.

## Negative nonlinear experiments
Conservative dual affine rank propagation reaches zero guaranteed relation at 3167854 checked points in 4648 intervals; not a proof of width lower bound. Dynamic rank update sampled 1024 arbitrary input patterns per two independent fixed histories; surviving 93 candidate relations on all old 2624 lanes not certified (12 q548-controlled candidates known dangerous). Do not delete based on finite samples. Stable controlled affine 61 windows / 949 paid all match rank, extension and partial flush no paid saving. No new full 896Q or <316000 result.

## Reproduction
Parent SHA256 8fee4d46e66eff350209c9f47d9189ef16cc6fe757ea0b54132be27387755fa7. C++17 Linux and NumPy. Source/receipts companion research ZIP, no input panels or raw user circuit committed:
```sh
g++ -O3 -std=c++17 public_dce.cpp -o public_dce
./public_dce parent.kmb public_keep.bits
g++ -O3 -std=c++17 affine_batch.cpp -o affine_batch
./affine_batch parent.kmb public_keep.bits affine_patches.bin
g++ -O3 -std=c++17 apply_affine.cpp -o apply_affine
./apply_affine parent.kmb public_keep.bits affine_patches.bin batch_affine.kmb
python pr441/compress.py batch_affine.kmb combined.kmb 466810518 471375548
```
Intermediate SHA a002d56c25153eee71bb31f382e1998c31e133a22abec0c5185d33294afd05c5; final SHA 2b59f440298ec15ad0150dbe29b0c051e5daacb51d1fd296301d82fe7f48bf11. Reuse #428 matched panels for replay. Lean checks 17 local parity, liveness, dirty pivot and delta laws, not parser/whole optimizer or DQI proof. Strict CI must actually pass. Literature: Patel, Markov, Hayes arXiv:quant-ph/0302002 (linear synthesis); Paradis et al. DOI 10.22331/q-2024-02-19-1258 (space-constrained uncomputation); Gidney DOI 10.22331/q-2018-06-18-74; #442 rootless Laurent/trace, #438/#440. No claim that these references establish full decoder correctness.

# Use the freed instruction budget for full-tape paid reduction

After exact 496702928-op compression, append a separate 24-pencil public-mask-only screen to the original seven-pencil portfolio. Preserve the old exact evaluation candidates; rank new candidates by the public sample screen and evaluate top three with existing exact support objective. No secret salt, verifier state or quantum data used. This is not a new nonlinear decoder. It is a measured use of the compression budget, not a new full score.

Raw diagnostic candidate 500737598 instructions exceeds cap and must NOT be submitted. DCE 304762 dead writes, 115875 affine epochs (2910967 exact symbolic output rows, 1469651 fewer instructions), and #441 physical quantum compression 439130 yield the final complete 900Q/498524055 KMB. Static paid317958 unchanged. All 2624 full replays: raw phase/syndrome equal to #428, all five error counters unchanged, 22 fewer executed paid, 2 improved lanes, 0 worse lanes. Ordinary/fresh each save 11/512; mean 316088.28125→316088.259765625 / 316104.349609375→316104.328125. Inherited low weight and zero-phase errors remain. New final SHA256 082aa2fc1d65bcc613746d43804a38021ab3e26ad3fd41150999098b094178e9. No official KickMix/score, no 896Q, no <316000. Keep separate 496702928-op configuration for maximum seam headroom.

Reproduction uses same #428 v5/map/mux/orig.sel and balanced.plan. Build the archive's portfolio/gray_portfolio_ssa.cpp with g++20. NEW_ANCHORS=10 SMALL_ANCHORS=0 PORT_ANCHORS=7 PORT_KEEP=2 PORT2_ANCHORS=24 PORT2_KEEP=3 ./portfolio2 mux.kmb coeff.txt extra.sel 12. The archive's splice_selector.cpp allows an intermediate research tape >499M solely for offline subsequent compression. Apply original #417 balanced.plan with #428 apply_plan.py, then regenerate public_keep.bits and affine_patches.bin. apply_affine.cpp checks all symbolic maps; fast_apply.cpp is equivalent column-splice serializer for the same plan. Recompute #441 interval after offsets [468631645,473196675). Check intermediate/final SHA256. Do not submit intermediate. See portfolio_receipt.json and separate source archive. New Lean lemmas prove monotonic objective admission under list extension and exact measured resource arithmetic, not equivalence of the objective with actual paid or full decoder correctness.
