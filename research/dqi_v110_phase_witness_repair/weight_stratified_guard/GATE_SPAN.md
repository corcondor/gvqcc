# Gate-level DQI affine loss and exact HMR transport

## Exact #385 diagnosis

The source tape is #385 SHA-256
9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9.
The two value windows were reconstructed bit-for-bit against their
native KickMix endpoints on 2,048 fixed-mask legal w17 training
lanes plus 192 independent w17 lanes. The guard was active on
every lane. The 1,034 explicitly conditioned CX in the second
window were captured immediately before and after in native KickMix,
so no unsupported uniformity assumption was made for them. Base
data are not committed.

* The first 24 rank-deficit increases occur at exactly 24 CCX,
  starting at 777,651,838 and ending at 777,682,927. Each actual
  control-product column restores its immediately preceding deficit.
  The locally rank-increasing products alone recover **none** of
  the missing directions at the end of the bracket. In contrast
  the pool of all 231 products allows an exact final readout on
  192/192 held-out lanes. The reported greedy map uses 158 raw
  products; this is not an optimality bound.
* The second 24 increases occur at exactly 24 HMR, starting at
  778,310,880 and ending at 778,315,907. Regular resets, CCX and
  conditioned CX did not increase the measured deficit in this
  bracket. Each pre-HMR target is an exact local witness.
  Their joint end-of-window observability recovers 24 directions;
  it does not recover the previous bracket's 24.
* Lean joinWitness proves that the spans with the old CCX target
  and with the updated target coincide when the actual product
  is included. It is not a global quantum equivalence proof.

## Transfer to the adopted Gray128

Independent static matching locates the complete 231/1071 CCX
sequences and all intervening quantum-value operands in the adopted
Gray128 tape, SHA-256
429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.
These are matches of value instructions, not of entire phase
histories. Native replay with frozen final B and live wires on this
adopted tape independently reproduces the same paired 0→24→48
deficit across the two intervals. See port_selected.json.

The 24 HMR in the second interval are consecutive draws in RNG
order. They have distinct q targets and classical outputs and
share a frozen scope. For each one, no intervening instruction uses
its target, reads or writes its result, or consumes an unrelated
random draw before the last HMR. Thus we can delay all 24 to the
end of the interval in their original RNG order. The emitted
complete circuit on the **adopted** base is
a6dfafe8ec823e7aaf02e652fb47c45f8278224f0f23fddfc8d284a1bbf396f9.
Counters: 900Q, 437,614,889 instructions, 317,994 static paid,
all unchanged. This is deliberately an exact scheduling change
for opening a simultaneous value/phase-observation boundary;
it is not an error repair, paid saving, or leaderboard change.

## Reproduce adopted transport

Use the original byte-pinned adopted KMB and native.hpp plus
hmr_splice.cpp in this directory. native.hpp is available in
research/pr385_reproduction at 9a2dd9141fbd4bd501e4f368b7a15261df980fab.
Compile transport_hmr.cpp and hmr_splice.cpp with C++17 (output binary splice). In a directory
holding adopted_hmr_positions.txt and the adopted tape:

    ./transport_hmr adopted.kmb >adopted_transport.patch
    ./splice adopted.kmb adopted_transport.kmb adopted_transport.patch
    sha256sum adopted_transport.kmb
    python3.12 transport_compare.py

The candidate's native frame replay observes the 24 still-readable
directions all the way to the common pre-HMR cut 393,210,989, with
paired deficit remaining 24. After the group the deficit is 48.
No quantum wire was added. This was checked with the 2,048 training
and independent mixed holdout panel; individual rank observations
do not independently certify phase.

Complete native equality receipt: on 2,048 ordinary matched cases
and 1,312 archived stress/mask cases, output qubits, raw phase,
classical masks and total paid counters are identical to the
original. Both tapes had 0 ordinary errors and a mean of
316,115.45068359375 paid on seed 202611290729. Both retain the 68
known restoration errors on panel4 and 64 phase errors on the
zero panel. This does not clear submission constraints and is not
an official 102,400-shot evaluation.
