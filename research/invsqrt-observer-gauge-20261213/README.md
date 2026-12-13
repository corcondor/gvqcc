# Observer-kernel gauge and joint carry experiments (2026-12-13)

Research only. No replacement candidate, no new official PASS, and no paid reduction claimed. Original circuit builder: Syed Asad Ali (Apache-2.0). Preserve upstream LICENSE and NOTICE when redistributing the original circuit.

## Pinned parent and indices
- SHA-256: aac3cb2d1db273279a6e3478812b65b3333e8028f604414745c81d5581c7715f
- 36Q, 33 rotations, 20703 instructions, expected paid 1421.4375.
- Parent receipts supplied by owner: default 59711.55044051515, notebook 59711.5013480177 (each 200540928 shots). These are not new verifier runs.
- Old indices 8985 and 9051 correspond to 9071 and 9137 in this parent.
- First two stages of the late joint window: [17031,17402), 19 CCX + 7 half-paid CCZ.

## Exhaustive carry-debt check
Place the owner-provided invsqrt36_1421_4375.kmb next to repro.py. Run python gauge_identity.py with NumPy installed. This is an all-input Boolean-polynomial replay, not the official verifier.

At cut 9085 define (u,w,z,k)=(q21,q24,q34,q15), and P=q0*q34 at cut 9071. Verified on all 3133452 inputs:
k = u XOR uw XOR z XOR uz XOR wz XOR P(1 XOR u XOR w).
Omitting the last term causes 396532 disagreements. The support sizes after propagating through the three succeeding carry factors are 198654, 99479, 50790. Thus the straightforward quadratic substitution does not disappear in the later carry chain.

## New finite-model searches
The broader experimental scripts and machine logs are delivered in the accompanying local archive, not in this GitHub commit. This commit includes the exhaustive audit and its replay dependency.

- Private HMR relabel / existing CCZ guard carrier search: 621 phase-only private measurements, 14 eligible CCZ carriers, 12 target sites. Samples 8182 and 8186; zero plans.
- Deferred cleanup of the 19 previous 4-CCX data-only routes: 399 paths; no all-phase solution on the 8185-point panel.
- Staggered measurement DP: 2978 states, 14126 phase queries, 2858 local phase hits, zero full routes on 8186 samples.
- Affine frame packing: 74 distinct cuts, 19 routes times 15 nonzero garbage directions. All encounter the sampled rank obstruction at cut 9193. This concerns the existing downstream data trajectory, not arbitrary nonlinear resynthesis.
- Exact paired product resynthesis for 9051: 97 legal product pairs, 92 data-valid removal tests, zero phase solutions. Late first selected pair (17112,17128): 43 legal product pairs, 301 data-valid target-removal tests, zero phase solutions.
- Observer kernel gauge with projected phase relations: 9051 4260 candidate actions, quotient rank 10, 28 linear-hit cut events; exact conditional two-gauge solve 603 columns, no witness. Late pair (17175,17357): 30746 candidate actions, rank 132, 50 linear-hit cut events, seven actual composition trials, zero witnesses.
- Joint arithmetic tangent model: 2546 single modifications for the late two-stage region; three linear hits, none survives actual data replay.

These are limited-model finite-panel searches, not global lower bounds. The local observer model preserves subsequent nonlinear controls and therefore does not cover arbitrary changes to the carry recurrence. The exact pure-scale emission obligation would remain even if a candidate passed the phase quotient. No candidate reached that stage. No new official both-salt evaluation was performed. No competition submission or merge.

Prior related records reviewed: #688, #689, #640, #612, #616, #480, #484. Earlier guard-tensor CI 49065733146 did not produce a candidate and skipped official verification. Do not label its job success as a circuit PASS.
