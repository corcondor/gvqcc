# Shifted paired-carry invariant, 2026-12-13 (research, NOT ADOPTED)

Parent: aac3cb2d1db273279a6e3478812b65b3333e8028f604414745c81d5581c7715f, 36Q, 33 general rotations, expected paid 1421.4375. Original circuit builder Syed Asad Ali (Apache-2.0); retain upstream NOTICE/LICENSE. User-supplied KMB is not republished.

Actual region [17031,17402): seven aligned digits, two seed products, three terminal/extra products, 19 CCX and seven conditional CCZ (22.5 expected paid).

Run paired_carry_audit.py with the owner-provided pinned KMB and repro.py in the same directory. Independent local execution completed all 3,133,452 inputs. No modified KMB or official verification.

## New actual relations

At entrance define f=q4 XOR q19 and b0=q26 XOR q35. First addend digits low to high are q35,q16,q34,q21,q18,q1,q27; second row digits are b0 followed by these shifted one place. Intermediate second-row input is first-row sum XOR f at all seven aligned digits.

For M=2^i, prefixes A,B satisfy B=(2A+b0) mod M. With original word X, initial carries C,D, and carry outputs c,d, put s=1-2f.
gamma_i = floor((X+(1+2s)A+s(b0+D)+C)/M) = c+s*d+s*a_top.
For f=1, gamma_i is -1 or 0, including the initial gamma_0=C-D-b0. In this branch, v_i=gamma_i+1, t=x_i XOR a_i:
c_next=x_i XOR t*(c_i XOR x_i); v_next=v_i XOR t*(v_i XOR x_i).
Exactly one carry propagates and the other is overwritten by x_i. All 10,966,207 f=1 aligned digit updates passed. f=1 is quantum data, not a classical probability discount.

Gauge r=c XOR d, k=c XOR r*b: f*r*k=0 at all seven aligned digit boundaries, verified including seeds. On f=1 the unordered carry orientation is determined by previous addend b; k=c*d. Seven aligned cell care sets are identical (56/64 words). Fifteen exterior HMR phase guards are distinct independent coins, so phase cannot simply discard orientation everywhere.

## Terminal invariant

Let L=q0 XOR q4, G=q3 XOR q5 XOR q19, b=q27 (all entrance coordinates). Final aligned c,d; define R=c XOR d XOR f, H=c*(d XOR f). Canonical c*=H XOR R, d*=H XOR f. The canonicalization chooses c*=1 when R=1; not an arbitrary exchange.

Exact full-domain identity (1 XOR c)*(1 XOR L)*(G XOR f)=0; c=L=0 for 660573 inputs. The terminal q3 is
G XOR L XOR f XOR H XOR R XOR (1 XOR L XOR R)*(b XOR f XOR R).
Canonicalization leaves q0,q3,q4 identical for all legal inputs, yet the final carry t=d8 changes by E=R*(1 XOR L)*(1 XOR c) on 427277 inputs. E*(1 XOR q3_out)=0. Only terminal carry phase coefficient b113 needs correction in this abstract terminal substitution; prior aligned phases still need their own correctness.

## Search receipts (local)
- f=0: 1566851; f=1: 1566601.
- R=1 at terminal: 2110752. Actual terminal output mismatches: zero.
- 56 exact aligned care words; 44 terminal care words. 64 transitions between gauges k=c XOR r*g(b,f), g affine in (b,f), screened by exact two-AND XAG synthesis; only the four constant-to-constant gauge transitions have witnesses. Thus do not claim a two-AND recurrence for g=b in that six-variable model.
- Terminal exact two-AND synthesis over 44 words, ordered/aggregate/gauge models: no witness. Different reachable side information or larger combined synthesis may change this.
- Omitting product 17148 and permitting new terminal output directions at 17325: 12258 samples, 1311 first factors (second unrestricted affine), 3933 target-class solves, no witness. Not a universal bound.
- New E phase screen: b113 written by HMR at 2384, stable thereafter; unchanged regions after that point, 5118 inputs, 247952 distinct same-scale quotient columns, no direct or two-column witness. Sample span saturated at 5107, so its membership provides no evidence of full-domain solvability. No exact phase plan.
- Paid gain: unestablished; no candidate KMB, no official runs, no merge/submission.

## Prior research and distinctions

- #612 majority-pivot and carry gauge: reuse exact Boolean convention, not its cost-neutral coordinate change as a new saving.
- #155 post-update majority HMR transport, controlled-addition identity: reuse phase repayment in new coordinates; not its unintegrated MAC cost estimate.
- #90 conditional carry cofactors / borrowed dirty line, #91 joint carry quotient and rank-one fanout, #96 reversible shared ladder, #107 physical-width joint DAG: reuse conditional factor and physical allocation constraints; do not rerun fixed atom order or 37Q frontier.
- #202 reversible shared recovery of retired digits: relevant to terminal orientation repayment, but different isolated ABI.
- #138/#142 factored carry phase consumers; #135/#137 carry-save/multilevel contraction; #156 live joint consumer: related arithmetic architectures, not transferable competitive gains without integration.
- #640 adaptive carry DP fixed local model; #688 handoff; #689 full product-relation basis; #687 global geometry; previous TWO_STAGE_RESULT.md: prior fixed-direction search is not an unrestricted lower bound.
- #62 moving nonlinear gauge, #95 carry-frontier replay, #616 time-dependent joint data/cache, #614 lifetime DAG, #615 persistent phase bank, #480 and #484 phase-gauge screens: relevant scheduling and phase cautions.

Links: https://github.com/corcondor/gvqcc/pull/155 and analogous numbered PRs in the same repository. Main untouched.
