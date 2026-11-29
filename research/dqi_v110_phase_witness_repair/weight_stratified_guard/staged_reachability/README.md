# Gray128 cut-to-output reachability screen

Tape: transported Gray128
`a6dfafe8ec823e7aaf02e652fb47c45f8278224f0f23fddfc8d284a1bbf396f9`
(900Q, 317,994 static paid). Its 24 jointly live source directions are
before instruction 393,210,989. Source forms and the ability to write an
output are different requirements. Do not use the 48-direction #385
affine experiment as a certificate for this Gray128 tape.

## Exact conservative filter

A correction may use any learned live source form only if its physical
XOR injection has a valid downstream destination direction. For a
fixed XOR displacement that follows the **same** path through the
suffix, parameterize the final displacement by the 840 syndrome
directions and pull it backward. No work or public register may differ
at the end. Ordinary CX and SWAP pull a displacement back reversibly.
For a classically gated CX with unknown guard, force its control
displacement to zero, so the active and inactive cases give the same
displacement. Unknown conditional swaps require equal exchanged
displacements. A CCX must keep the nonlinear update equal, and
measured/reset operands cannot be disturbed. The strict phase mode
keeps each sign contribution individually invariant. Constraints are
substituted into an independent coefficient basis over GF(2).
The resulting dimensions are for this restricted family, not
upper bounds on general, branch-dependent or phase-canceling repair.

Classical scope handling uses actual PUSH/POP structure. An
optional optimistic pass assumes the particular outer scope b692730
is active, with the PUSH/POP indices 3,128,688 and 437,317,319;
it is checked on the directed replay panel, not assumed universal.
Ignoring phase further relaxes only the listed phase constraints.

The strict all-branches family has dimension 840 at cut 437,400,000
and vanishes at instruction 437,315,616. The fixed-outer-guard
family has dimension 720 at cut 437,000,002, 364 at 436,000,000,
and zero by 435,121,925. Even ignoring individual phase
contributions, fixed-outer-guard dimension has reached zero at
435,120,005. All these cuts are well after the captured source.
Thus the direct fixed XOR transport screened here cannot connect
those sources to the final output. A staged repair must consider
branch-dependent transport, coordinated nonlinear updates, or
replacement of a suffix interval. Zero in this screen does not rule
out such routes, or phase-aware algebra that allows cancellation.

## Reproduction

Build with `c++ -O3 -std=c++17 -I.. suffix_screen.cpp -o suffix_screen`
against the same native KMB reader recorded in the parent directory
(or `research/pr385_reproduction/native.hpp`).
Give the tape path and a space-separated list of instruction cuts;
use `SCREEN_OUTER_ACTIVE=1` and optionally `SCREEN_IGNORE_PHASE=1`
for the corresponding variants. All indices are zero-based.

## Directed KickMix screen

A live checkpoint taken from the actual tape was replayed under a
common restarted suffix seed with all 900 quantum and 795,683
classical values restored and the outer guard verified active.
Inputs were 16 each at weights 0, 15, 17, 18, 35, and ordinary. The
baseline has 16/16 value failures at both 15 and 17, and none in the
other groups. Independently toggling each of the 24 HMR target lines
before the block did not change terminal values on any of the 96
lanes. In contrast, 28 out of 29 other sampled destinations affect
terminal values. No one of the 1,248 source/destination pairings
screened via the fixed-X derivatives repairs an entire weight-17
lane. The largest partial bit reduction in that screen is 214 bits
over 16 weight-17 lanes, at the cost of 25 newly failing control
lanes among weight 18, 35 and ordinary. Not a repair.

`staged_probe.py` runs this screen; give it additional switches
as `source:target` arguments to execute those CX mutations
directly at the checkpoint and check against the estimated effects.
KickMix 1.0.0 and the official DQI verifier are required. The
restarted suffix experiment is not a continuation of the original
prefix RNG; each comparison uses an identical restarted seed.

The source-span tensor test therefore should not use a final
direction basis of arbitrary output toggles. Those directions must
come from an actual certified interface, or the equation predicts
transport the unmodified circuit does not support. No adoption,
submission, or claim about official scores or repaired values.

The three highest-ranked pairs (102→636, 126→214, 41→15) were
also applied as native controlled gates, rather than inferred.
Terminal value and phase matched the predictions on all 96 lanes
for each pair. They fixed no weight-17 lanes and introduced,
respectively, 25, 25 and 27 value failures in the previously clean
weight-18/35/ordinary controls. The directed suffix paid counts and
public masks were unchanged.
