# Gray128: physical phase-only trial rejected; #385 value repair remains open

Research only. The captured 48 directions at #385 cut 776,566,000
(69172f8) are a separate value recovery result. The 665 CX changes
coordinates but does not preserve the coordinates through the decoder.
In particular, on the fixed-mask w15 panel the final value/desired
output joint rank requires 96 extra affine directions, not 48; a
simultaneous linear recovery using only the 60 non-output wires is
insufficient. This is not a bound on reversible sequential or nonlinear
recovery. The high-weight drop in the separate V110 witness is not used
as evidence about this baseline.

## Physical Gray128 experiments

The base is the byte-pinned transported Gray128
`a6dfafe8ec823e7aaf02e652fb47c45f8278224f0f23fddfc8d284a1bbf396f9`.
Two unconditional HMR coins at zero-based gate indices 437139154 and
437159023 have a measured terminal phase derivative of one on all 64
w0 probes and zero on 320 other probes; their measured target is zero
on all those lanes. A conditional observation at gate 437008746 is
not a confirmed culprit; it was inactive on all 384 direct probes.

A signed HMR repayment is an XOR sum. In particular, dropping the
Z/CZ terms while accidentally leaving NEG is not a whole-block
experiment. The [KMB operation table](https://github.com/quantumlib/Qualtran/blob/main/docs/kickmix/kickmix_binary_format.md)
assigns 0x80 to NEG_IF. The 39-gate partial deletion is included
only as a rejected control. An independent physical edit deletes all
41 direct conditional phase consumers, retaining both HMR and the
two reused classical records. It has 900Q, 317,994 static paid gates,
and 437,614,848 instructions versus 437,614,889. Its raw SHA-256 is
`ddb9b34e08be70b05ed8da16219168546b4b8fa9017c97d9769059f5da4db6f4`.

On paired native replays (768 directed plus 1,312 archived inputs),
all 900 quantum outputs, public masks and executed paid totals
are unchanged. This is NOT a working fix:

- Independent w0 panel: 65 to 66 phase errors, 27 corrected and 28 newly failing.
- Archived zero panel: 64 to 69 phase errors.
- Archived mixed panel: 68 value failures remain; phase-only errors rise from 2 to 4.
- The normal archived 512 and known batch165 512 both remain clean.

A second splice replacing the two HMR with R plus BIT_STORE0 gives
the same aggregate error counts on the paired inputs and leaves the
ordinary 2,048-panel mean 316088.3212890625 and output digest unchanged.
A fresh RNG after a checkpoint at 436,000,000 no longer affects the
tested w0 sign with that splice, but fresh RNG at 424,000,050 still
does. This separates late noise from outstanding earlier phase debt
on those probes; it is not an all-input correctness claim.

## Reproduction

Install KickMix 1.0.0 and put the official DQI evaluator on PYTHONPATH.
With the exact transported KMB, build the inspected trace and splice:

```sh
c++ -O3 -std=c++17 -I.. inspect_coin_consumers.cpp -o inspect
c++ -O3 -std=c++17 ../hmr_splice.cpp -o splice
./inspect transported.kmb > coin_consumers.txt
python omit_phase_consumers.py transported.kmb coin_consumers.txt phase_patches
./splice transported.kmb no_late_phase.kmb phase_patches/*.patch
PYTHONPATH="..:${PYTHONPATH:-}" python compare_phase_repair.py transported.kmb no_late_phase.kmb
```

Optional third argument is the local archived panel directory; none of
the input panels or circuit files are published here. The earlier
CoinFlip Lean CI checks the HMR relabeling identity, not correctness of
the rejected edits. No adoption, competition submission, or score change.
