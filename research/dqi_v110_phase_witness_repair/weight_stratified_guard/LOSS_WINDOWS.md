# First and second affine readout loss windows in exact #385

Tape is unchanged. These are finite-panel affine observability tests,
not a score or repair of the complete circuit.

The first 125,000-instruction bracket, 777,600,000 to 777,725,000,
is exclusively 124,769 CX and 231 CCX under the frozen outer guard.
There are no resets or measurements. KickMix reversed that exact
unitary slice on 1,024 arbitrary 900-bit states with zero mismatches
and zero phase change. A conservative commuting identical-CCX scan
removed no paid gates. The loss of affine readout here is therefore
not literal bit erasure; information moved into nonlinear coordinates.
No direct reversed 32-gate signature appeared in the sampled late
862M–867.676M return (filtered CX/CCX stream), not a proof that no
algebraically equivalent inverse exists.

By the sampled 777,690,000 cut, paired with final B, the w17 combined
48-bit seed has a 24-dimensional deficit. Either 24-bit parity half
alone already has the full 24-dimensional deficit. The first transition
is therefore not simply one parity half vanishing: the 24 relations
still accessible are mixed between the halves. More precisely, the
images of the two halves in the quotient by span(B,W) coincide and
each has rank 24. This suggests carrying independent combinations,
rather than reserving a named pair of field-word registers.

The second bracket 778,225,000–778,350,000 has 300 resets and 386 HMR
instructions (131 HMR result bits and 264 distinct reset/HMR targets);
by cut 778,320,000 the paired seed deficit is 48. No particular reset
was identified as causal. At several active cuts the present W has
rank 900 and the join with the fixed 48 capture coordinates has rank
948 on the w17 panel. Simply adding affine storage while preserving
every existing intermediate linear observable is ruled out at these
cuts. This rank statement is not a lower bound for nonlinear routing.
A true 900Q repair must replace/reroute arithmetic or phase-aware
uncomputation; adding the previously verified 665-CX capture alone
does not suffice.
