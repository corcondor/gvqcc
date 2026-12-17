# InvSqrt 36Q — shared facts for the 1,420.375 attack (2026-12-14, read this first)

## Goal
Find a REAL circuit that beats the parent on the OFFICIAL cost, i.e. lower expected paid (CCX+CCZ+CSWAP executed,
expected over the random HMR outcomes) without raising the official cost (qubits 36, 33 general-angle rotations,
T ≈ 5.5, min_margin ≥ parent's unless the paid saving pays for it). The owner wants ARITHMETIC-LEVEL
reconstruction driven by what the suffix needs ("サフィクスが必要とする関数から算術を作り直す"), invariants and
lower bounds, and global/broad search. "固定算術の局所削除" (peephole deletion inside unchanged arithmetic) is NOT
what is wanted; re-deriving a block from the function its consumers need (care set = reachable states, plus
observability: only what later ops read) is.

## Parent (base of all work)
* `C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb` = PR #691 circuit dfdc5f82 (SHA-256
  dfdc5f823bccd6b53f0db7d0b6f422845f38b3724da9e8c73813fc9c48c01c8f), 20,644 ops, 36 qubits, 6,112 classical bits.
  Official (unmodified verifier, both salts x64 shots): PASS, default 59,673.255, notebook 59,673.279,
  expected paid 1,420.375, min_margin 58,803,291 (worst ratio 0.998569 at x=716), rotation eps 3.0347e-13.
  Independently re-checked here with invsim: outcome-independent (12 random vectors), clean, estimate 1420.372.
* `ops.txt` (same folder): `index<TAB>op text` for all 20,644 ops (0-based op index = position in C.ops).
* `per_tof.json`: op index -> execution probability for every CCX/CCZ/CSWAP.
* Regions: forward [0,7436) = 627 paid, all unconditional; rotation stage [7436,8520) = 98.5 paid (one CCZ
  conditional, op 7642 `CCZ q18 q22 q0 if b474`); mirror/cleanup [8520,20644) = 694.87 paid
  (612 unconditional + 82.87 conditional). Probability classes: p=1 1,337 ops; p=1/2 150 ops (75.0); p=1/4 20;
  p=1/8 16; p=1/16 10; p=3/4 1.
* Arithmetic (public lineage Syed Asad Ali -> ahoirg 64-row table -> Atakan angle refit -> Asterios early HMR ->
  36Q compression -> rank36/path36 (ChatGPT line) -> 1,420.5 -> 1,420.375): exponent normalization (ladder +
  barrel shifter); integer square root consuming the input into 12 root bits + 10 residual bits (13 stages);
  64-row coefficient table (6 address bits = top root bits; 13-bit intercept + 7-bit slope; loaders ~27+29 AND,
  table fused into the multiplier network 3513-4930: no wire ever holds a non-trivial function of the address
  alone); 9 product rows; non-restoring division (24 digits, divisor truncated to a 12-bit window after row 12);
  y-word = 2/sqrt(x) bits k=3..35 assembled by a 4:1 mux and 33 Z_POW rotations (one per binary level
  2^28..2^60 ticks); then measurement cleanup and the mirror (inverse) arithmetic restoring x.
* The other session's newer circuit 1,419.375 (certified, both salts, SHA 05ce1650…) is copied READ-ONLY to
  `ref/invsqrt36_1419_3750.kmb`. Its only change vs the parent: forward ops ~4421-4429 and ~4462-4470 (the two
  top carries `CCX q7 q11 q9` / `CCX q9 q11 q7` of two 5-bit adders HI_2=(HI_0+q0+f(V)) collapsed to one CCX
  using that the sum lies in [32,79]; ancilla q21), and the b283/b278 cleanup in the reverse (ops ~13978, ~14034).
  Prefer changes that also apply on top of it (stackable); say whether yours is.

## Cost model
cost = 36 x (E[paid] + T_total/4), T_total = t_base + R(0.56 log2(1/eps) + 5.3), eps = pi*min_margin/2^64/R, R=33.
1 paid = 36 cost. 1 rotation ≈ 7.2 paid. margin x2 ≈ 4.6 paid. 1 qubit ≈ 46 paid. 1 T ≈ 0.25 paid.

## Tools (copy, do not edit the originals)
`tools/invsim.py` = exact bit-sliced replay of ALL 3,133,452 inputs (lane i = x=i+1) for one global HMR outcome
vector (official semantics: outcomes are fair coins independent of x; classical bits only from HMR/BIT_*).
    import sys; sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
    import invsim as S; from heavy import heavy
    with heavy('my-tag'):                    # MANDATORY around every replay / big array (global 2-slot lock)
        C = S.load('C:/.../parent.kmb')      # C.ops[k] = (lineno, name, qargs, bargs, cond, n_angle); C.lines = text
        r = S.replay(C, outcomes=None, snap_ops=[k1,k2], hook=None)   # snaps[k] = all qubit planes BEFORE op k
        th = S.theta(r); err = S.error(th); S.margin_stats(err)
        res = S.check(C, K=12, seed=7)       # zero branch + K random outcome vectors: phase identical & state clean
        est = S.estimate(C, chunks=12)       # official-equivalent E[paid], margin, eps, TE, cost (per-op probs in _per_tof)
    planes: uint64 arrays of W=48,961 words; S.unpack(plane) -> uint8[NX]; S.pack(bits) -> plane.
    Build a candidate: take C.lines (kickmix text, one op per line; header lines are REGISTER/APPEND_TO_REGISTER),
    edit, then S.build_from_lines(lines, out_path_kmb) -> sha256 (lossless round trip). Op text format examples:
    `CCX q7 q11 q9`, `HMR q9 b278`, `CZ q15 q11 if b278`, `PUSH_CONDITION if b2205` ... `POP_CONDITION`,
    `BIT_INVERT b476 if b283`, `NEG if b283`, `Z_POW q3 <exact dyadic>`. New classical bits must be < 6,112 or the
    register must be grown consistently; new HMR bits must not collide with existing ones.
* One replay ≈ 3-5 s and ~300-600 MB; check(K=12) ≈ 45 s. This PC: 15 GB RAM, often <6 GB free, pagefile on a
  nearly full C:. NEVER run more than one Python process at a time per agent, never >1.5 GB per process,
  always inside heavy(). No multiprocessing pools. Run Python as `python -X utf8 -I script.py`.
* Use absolute paths. Write ONLY inside your own lane folder `C:/Users/81808/.openclaw/gvqcc/isq36/p14203/<lane>/`.
  Never write anywhere else; never read/write/kill anything of `C:/Users/81808/.openclaw/gvqcc/invsqrt36_work`
  (another live session). No git, no network downloads, no Kaggle, do NOT run the official verifier (the lead does).

## Acceptance for a candidate (self-check before reporting)
1. `S.check(C, K=12)` ok = True (zero branch + 12 random vectors, identical final phase on every x, clean state,
   n_fail 0); 2. `S.estimate` toffoli_mean below 1,420.372 by ≥ 0.06 (noise ~0.005) with min_margin unchanged
   (or cost lower if margin changes); 3. report the exact op ranges you changed and the SHA-256.
A sample-only or analysis-only result is NOT a candidate; label it as such.

## Already CLOSED (do not repeat; numbers are on the 1,420.5 parent, same structure)
* Angles: 33 angles + constant already LP-optimal (margin ×1.0000); any single rotation drop infeasible (33/33,
  best margin −3.9e7); rotation planes real rank 34/34 (no merge); R ≥ 33 for this phase architecture.
* Free per-row table offsets (continuous, generous): margin ≤ ×1.274 (row const), ≤ ×1.405 (+ h/(2r) term),
  ≤ ×1.275 (row×class const) — i.e. ≤ 2.27 paid-eq from table values alone.
* Retaining values on free wires to replace a later recompute CCX by CX: 0 (width saturated: 2,823 full-width ops
  in 269 intervals; nearest blocks 7590 (19 full-width ops), 8128 (34), 16506 (46)).
* Phase debts (HMR of v(x) leaves (−1)^{b v}): of 116 debts that trigger conditional Toffolis, 93 clean ones: none
  payable by multi-time Z + one-time CZ (Clifford), none by adding 1-2 CCZ (sample hit b1388 fails on 3,080 x);
  XOR-merging debts 0; b1384 linear-span payment fails on 11 inputs (c1384 banned). Late-mirror conditional
  CCZ payments 16956-17579 and 20485-20613: no two pay identical functions (checked today).
* Single CCX dead/affine/same-control: 0 on the full domain (1,359 executed Toffoli-class ops). Pair collapses
  were scanned globally by the other session (found only B1+B2).
* 35Q: infeasible within +47 paid. Conditional CCZ ≤0.375 / rounding ≤1.6 are small open items.
* ChatGPT line: q14 5-control retention ≥5 products; other 10 adder rows with individual carries ≥3 products;
  b1986/b2009 sign deferral impossible; b1778 single CCZ impossible (Plücker); b1262/b1315 need 1.5 paid each;
  early release before b1616 raises rank 3478→3479. Others (GitHub): single deletion 13685 wrong sign on 21,725 x;
  forced-deletion LP of 17 rotations and 8968 feature refit worse; b2124 group CCZ synthesis; 236k single
  forward/reverse pair replacements; 76 long-range residual CCZ; window 17031-17402 lower bound 4.75 (= parent).
* Error budget (12/12): final rounding 19%, division tail 23%, table interpolation 10-20%, product rounding 4-9%,
  rest ~40%; precision is binding (equi-oscillation: classes s=4..10 all at 5.88e7) — dropping quotient bits or
  carries in the last division chain fails (margins negative after refit).

## The other live session's lanes (AVOID duplicating)
B1+B2 (forward 4418-4500 + its reverse), Y9/threshold CSA region (mirror [13408,13782)+ and its "k=2 joint
generator" neighbours with wires q33,q12,q20,q8,q24,q0, 175/256 reachable states), debts b474 (op 7642),
b1354 (op ~13062), b1986, block at op ~16238, window 17842-18297, rotation don't-care scales, window rank
deficiency scans, global affine/pair CCX collapse scans, exact 3-AND / depth-2 synthesis of small windows.

## Addendum 12:35 — mid-mirror conditional clusters [11400, 13408) (new lanes mir_mid_a / mir_mid_b)
Census (quick/mid_census.py): 105 Toffoli-class ops, expected paid 46.50, of which 32.50 conditional in 91 ops
(paid per 250-op window 11250:4.00 11500:5.00 11750:5.00 12000:4.87 12250:4.50 12500:6.75 12750:6.25 13000:6.75
13250:3.37). Triggers (expected paid): b1181 3.50, b1180 2.50 (b1181 = NOT b1180; b1180 = HMR q9 at op 11657),
b1266 3.00 / b1267 3.00 (b1266 = b1180 ^ b339, b1267 = NOT b1266), b1318 2.50 / b1319 2.50 (b1318 = b1180 ^ b332),
b1358 2.00 / b1359 1.50 (b1358 = b1180 ^ b326), b1380 2.00, b1262 1.50, b1354 1.50, b1315 1.50, b1215 0.75,
b1216 0.50, many 0.125-0.25 singles; b2146 & b1359 0.25. b339/b332/b326 are FORWARD coins: HMR q21 b339 (op 4824),
HMR q21 b332 (op 4728), HMR q27 b326 (op 4642), inside the forward table/multiplier block (debt of b339 also
deferred via `BIT_INVERT b477 if b339` at op 7002). b1180 is XORed into ~10 later trigger bits (b1221, b1266,
b1275, b1299, b1318, b1325, b1340, b1358, b1363, b2146, b1373). So the region contains COMPLEMENTARY BRANCH PAIRS
(both branches cost Toffolis: e.g. 6 paid if b1266, 6 paid if not) — understand why both branches need work and
whether one branch can be made free / the work shared.

How PR #691 saved 0.125 paid ("coin separation", owner-approved mechanism): erasing a wire w = HMR w -> coin c
leaves the phase debt (-1)^{c·v(x)}; it is free (CZ/Z) if v is quadratic in values live at payment time, otherwise
something is recomputed under PUSH_CONDITION (expected cost = P(trigger) × recompute cost). When k debts need the
same recomputed value the trigger is the OR of k fair coins: 1-2^-k. In the Y9 block the P5 recompute had k=3
(7/8); rewriting the reverse so that only 2 debts need P5 (a 3:2 CSA (maj, xor) re-encoding plus reachable-state
invariants P5·q24=0, P5⇒q8 found on all inputs) made it 3/4: −0.125 paid. Generalize: (a) re-express a debt with
care-set identities so it needs fewer/cheaper recomputed values; (b) pay a debt while its operands are still live
(change erasure order); (c) merge separate recomputes of the same value under OR (two p=1/2 blocks -> one p=3/4
block saves 1/4 of the recompute); (d) for complementary branch pairs, find the common work and do it once, or
pick what is measured so that one branch needs nothing; (e) reduce degree on the care set (the 1,420.375 Y9
function is degree 7 on all 128 states but degree 5 on the 105 reachable ones).

Other live session (12:22-12:28 files): exact SAT/CEGIS on B1+B2 (Q0, T2, HI_0 outputs, reverse h3_0/h4 with
4 CCX), and a whole-circuit scan of the 1,419.375 circuit testing for EVERY CCZ whether a·b·c is in the quadratic
span of the 36 live wires at that line (1,024 stratified inputs), plus carry pairs in adders. Do not repeat those
two exact tests; deeper structural redesign of the clusters is ours.

## Addendum 12:40 — recompute census (quick/recompute_census.py, out: quick/recompute_census.out)
Product planes of every executed CCX/CCZ/CSWAP hashed over 6 outcome vectors (zero, one, 4 random); 247 pairs of
ops compute identical products. (1) Inside [11400,13408) the same partial products are recomputed under several
nested coins: 11673/11772 (q35·q10), 11683/11776, 11715/11793, 11824/11967/12031, 11832/11970/12103,
11848/11974/12107, 11873/11956/12078, 12420/12508/12531, 12446/12519, 12844/12916, 12950/13016, 13216/13281.
(2) Those mid-mirror recomputes equal FORWARD products of the table/multiplier rows: 4928 (q16·q33) = 11683,
11776, 11832, 11970, 12103; 4942 = 11715, 11793, 11856; 4949 = 11724, 11873, 11956, 12078; 4793 = 12455, 12580;
4800 = 12473, 12588; 4610 = 13121, 13224; 4617 = 13131, 13240; 4624 = 13194, 13249; 5003 = 11347. So
[11400,13408) undoes forward ~[4600,5010) (coins b326/b332/b339 are erasures inside it). (3) "Compute at t,
conditional recompute of the same product ~30-80 ops later" (each 0.5 paid): 9165/9243, 9186/9222, 9291/9356,
9307/9338, 11260/11339 (p .75), 11266/11347, 14102/14163, 14197/14251, 14356/14412, 17418/17536, 17768/17831,
17784/17813, 18154/18217, 18170/18199, 18348/18377; late-mirror recomputes of forward isqrt products: 2161 = 17813,
1937 = 18377, 899 = 19738.

## Addendum 13:35 — external closures published today (branch research/invsqrt36-b1b2-paired-carry-rank-20261214, 099ac311)
A third actor (independent B1+B2 variant 40dc0aa0…, 1419.375, unofficial) reports, all "no reduction":
* Normalization ladder [646,723) 14 CSWAP: joint rank cut-cover LOWER BOUND 13 (so at most −1 paid there);
  joint greedy 22 tries / triangle reverse search: no 13-slot physical construction (not exhaustive).
* 950 sampled arithmetic windows (2-8 unconditional nonlinear gates, no meas/rot): 102 with rank slack; exact
  ANF on 8 windows: 2-products-to-1-direction intervals only [6455,6484) and [8248,8255); first sparse affine
  factor 6975/7421 candidates and 4525 observer-condition candidates at 6455: 0 solutions.
* Global sample->exact scans on the whole circuit: single CCX/CCZ (1 candidate), time-shifted payments
  (729 checks, 7 candidates), measurement branches (33,399 checks, 11 candidates), measurement-phase pairs
  (985 checks, 1 candidate 20504/20510, contradicted with 138 constraints rank 103): none adopted.
* 33 rotations kept, smallest-angle features 16/27/10/0 replaced by clean-cut 1-2 wire XORs + LP: no candidate.
* B1+B2: reverse chart K = ((H+f+q0) mod 32) XOR 7 on 1357 states; each paired product cannot be reduced to one
  keeping the other 7 products (2,232,448 representatives); simple 2-row affine addition excluded.
12/12 ledger: mirror cleanup premium ~82.8 TE was DP-optimal within its class; ~15 TE per extra free wire
(no source of free wires found). Linear window rank deficiency was scanned by the invsqrt36_work session.

## Addendum 13:45 — width profile of the mirror (quick/rank_scan.py 8520, zero outcome vector, all inputs)
At 1,457 points (every Toffoli-class op and HMR from 8520): zero wires and extra wires obtainable by CX-only
(affine) compression (37 - rank{36 planes, 1} - zeros). 167 points are full width (0 zero, 0 affine slack).
Affine slack exists at 153 points; with <=2 zero wires only at 8523, 8550, 8588, 8641, 12208, 12710, 12721,
12750, 12809, 13055, 16243, 16599, 19012-19036, 19243-19252, 19344. Mid region: 3 zero wires during most of
12321-12690 and 12916-13090; full-width moments at 12466, 12492, 12497, 12899, 12904 (block keeping a product
across them). Only the zero outcome vector was scanned (conditional ops can change values in other branches).
