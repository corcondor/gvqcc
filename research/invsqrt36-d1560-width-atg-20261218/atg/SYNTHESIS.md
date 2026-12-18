# Synthesis: six arithmetic-tensor-geometry (ATG) readings mapped onto isq36 D1560 (2026-12-18)

Inputs: `FACTS_ATG_READING.md`, `FACTS_D1560.md`, `FACTS_ROUND2.md`, the six reader notes in `atg/*/notes.md`, the
lead's width probes in `quick/` (capacity, lifetimes, evict_cover, evict_probe, cubic_probe, determined_probe,
determined_all), and three light measurements of my own (section 7). Nothing was submitted, committed or pushed, and
the D1560 folder was only read.

## 0. Bottom line

* **None of the six sources contains an inequality or a construction that beats what is already in use.** Every
  lower bound in them bounds a *wire / entanglement* resource of a multi-party tensor in which site-local linear maps
  are free. Our resource is the non-Clifford count, and CX/CZ/SWAP are free across every cut. The arithmetic
  ("two-error") theorems need a 2-adic error G in 2^q Z with **q >= 1**. Our phase is taken mod 1, so whole turns are
  G in 2^0 Z, q = 0, and the bounds are vacuous. They are also asymptotic in tensor powers (we run n = 1), and they
  use a Frobenius (average) error where ours is per-x worst case. The constructions (Karatsuba/Toom interpolation,
  symmetrization, border rank, the parity tensor of rank 2) need characteristic 0 or many scalars, and fail over F2.
* **What the reading does settle is the width question's type.** Every time-slice cut has flattening rank
  <= 3,133,452 = 2^21.58. So information can only prove **>= 22 wires**, and can never show 36 or 35 is needed. The
  36 -> 35 question is purely what the re-encoding costs in paid gates. Break-even at 35 wires is **46.4 paid**: the
  cost is 35*(1,625.33 + dpaid) < 58,511.7 iff dpaid < 46.44, with the margin unchanged.
* **Measured today (all exact, all 3,133,452 inputs; section 7):**
  1. The long-parked exponent flags q13, q17, q28 are idle in every branch over (926, 9084), which spans 192 of the
     315 capacity-0 stretches. They are functions of L = floor(log2 x) only, and they carry **irreducible**
     information. All 8 joint values occur, and for every nonempty subset D the fiber size is r_D = 2^|D| given the
     other wires. So none of them can be evicted, and no subset can be compressed by even one wire, at op 927, 9084,
     48263 or 48264.
  2. **35 wires is not closed by lower bounds, and not shown feasible.** The question is whether we can evict a
     parked value (free HMR) and rebuild it later for >= deg-1 ANDs, at a total below 46.4 paid. The lead's
     `determined_all` found 450 of 890 parked scratch values rebuildable, and 2 stretches with none. On that result,
     the cheapest stretch-level cover has these lower bounds (all exact numbers; 7.2, 7.4, 7.5):

     | model | lower bound |
     |---|---|
     | lead's touch model, scratch values only | **56** paid, 39 evictions |
     | + the x-register values that census skipped | **47.0**, 35 evictions; stretch 47669..47702 uncovered |
     | + an idle value whose span ends in the circuit's own HMR counts as a free drop (move the HMR earlier; the value is provably determined there) | **40.0**, 37 evictions |

     So the optimistic bound is **below 46.4**. It is not a bound on the real cost:
     * diagonal reads are ignored (in the scratch-only cover they added an estimated 27.5);
     * real AND counts are above deg-1;
     * other branches are not checked.

     The lead's touch rule also treats SWAP/X as uses; they are relabels. Run 47669..47702 is fully coverable by a
     SWAP-moved value: q34 -> q30 -> q25, HMR at 47797. But that value is read by 49 CZ (and 1 Z) at 47710..47796, so
     it must be rebuilt after the run (7.5).
  3. The lead's lifetime tool counts only *modifying* ops of the *zero* branch, because the invsim hook fires only
     for X/CX/CCX/CSWAP/SWAP/HMR/R. So a "parked" wire can still be read by CZ/Z/CCZ/Z_POW, or by conditional repays
     in other branches. Examples: q24 over (13212, 18232) has 7 conditional CZ reads (if b474) whose partner is
     modified on both sides; q34 over (13227, 17690) has 4; q29 over (13220, 18214) has 10. Any eviction plan must
     audit reads in every branch.
* **Ranking (section 6):** no attack has better than low odds.
  * The width lane is the only large prize. In the lead's touch model it is a loss in lower bounds (>= 47.0 >
    46.4). It **reopens** once the circuit's own HMRs are used as free drops (>= 40.0 < 46.4), with only 6.4 paid of
    headroom and reads unpaid. Its odds are low.
  * The cheapest paid lane is an exhaustive forward single-deletion / whole-turn scan, worth ~2 paid per hit.
  * The rest only closes.

## 1. Sources and the OpenAI paper

| key | source | what it is |
|---|---|---|
| zeta-math-notes | github.com/Zeta-walker/math-notes @aba6526 (en.tex 7,441 lines) | K. Okamoto, study notes; Appendix B gives a checked elementary proof of ATG Thm 2.1 |
| perelmanai-book | perelmanai.github.io/atg/book.pdf (126 pp.) | "Arithmetic Tensor Geometry Done Right", independent, handle-only author |
| hayashiyus-feynman | hayashiyus.github.io/books/atg-feynman.pdf (28 pp., SHA-256 5287104...) | lecture notes: Feynman diagram -> cut rank -> two-error bound |
| unaoya-site | unaoya.github.io/tensor-geometry/ | study notes by "Claude (Anthropic), GPT (OpenAI)", edited by N. Umezaki; Lean examples |
| kishi-atg | github.com/takehirokishi/arithmetic-tensor-geometry @a2a5043 | 10-page Japanese guide to ATG §1.1-1.3; the reader checked it against main.tex |
| penrose-cards | github.com/kentoo8/penrose-cards @93296a4 (README 1,746 lines) | high-school-level tutorial, cards and wires |

**The OpenAI paper the owner meant:** *"Arithmetic tensor geometry"*. Author field "OpenAI" (organization only, no
individual names). OpenAI Math Release preprint, version of **11 December 2026** (main.tex date 9 Dec 2026), 104 pp.,
unrefereed. Family 382, "Arithmetic tensor geometry, periods and transcendence".
* PDF: https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf
* TeX: `.../Arithmetic-tensor-geometry-December-11-2026/build/main.tex` (8,156 lines).
* Pinned copies: raw at commit 2c4c41bc28c6b9ea621a8ca587988cfff55c269c (hayashiyus); commit 0a7d702 (unaoya). The
  folder was added by openai/math commit 2c4c41bc28 on 2026-12-12 (penrose).
* Results the sources use: Thm 1.1 (two-error inequality), Cor 1.2 (asymptotic wire bound), Thm 2.1 (finite rank
  bound under norm + 2^q error), Thm 5.8, Thm 8.1, Thm 16.1/16.4/16.5/16.7. Appendix A (tensors of finite abelian
  codes) is its only finite-group setting.
* Companions, also by "OpenAI":
  * "Euclidean geometry in the asymptotic spectrum of tensors" (24 Nov 2026; prerequisite; raw at commit 92b516e).
  * "Adelic comparison for tensors and Hodge filtrations" (11 Dec).
  * "Simultaneous adelic comparison and arithmetic tensor geometry" (14 Dec).
  * "The matrix multiplication exponent is nine fourths" (24 Nov).
  * Number-theory applications (abc, ERH, Schanuel, ...).
  * Index: https://github.com/openai/math and `history.md`.
* No source contained text addressed to an AI. The only AI mention is a human UI label on unaoya's lab page.

## 2. The merged toolkit, grouped by what each item bounds

Status key:
* **USED** - already in the brief's list.
* **RESTATE** - same content as something used.
* **NEW-closes** - new, but can only prove a bound.
* **NEW-n/a** - new, but does not apply to our model.
* **NEW-gain** - would allow a cheaper construction. There are none.

### A. Width / information across a time slice (bounds: live wires)
| # | statement | locations | status | on D1560 |
|---|---|---|---|---|
| A1 | cut bound: rank_{L/R}(T) <= prod_{e in cut} d_e, i.e. sum log2 d_e >= log2 rank | hayashiyus p15 Prop 3 (+p6 Prop 1, Ex 1 p26-27); penrose §9.2 Def 9.3 l.1459-1481, l.1405-1420, l.1513; zeta def:lcut 3812, thm:lcutprop 3855, cor:lsandcut 3875, cor:lcross 4125, try-it 3976-4000; perelmanai Thm 2.2/2.3 pp.19-20; unaoya EG #int:three-sites, #ex:max-cut; kishi G5 (main.tex:303-305) | NEW-closes (meta) | time slice: live wires >= ceil(21.58) = **22**. Cannot certify 35 or 36. The 37/37 capacity is a property of the current schedule only. |
| A2 | Schmidt entropy S <= log2 rank, with equality iff flat | hayashiyus p13 Prop 2 (3.1), Ex 3 p26 | NEW-closes | uniform x gives 21.58 bits; **14.42 of 36 wire-bits are redundant at every slice**. Says where slack exists, not how to use it. |
| A3 | wires merge (k wires of sizes d_j = one wire of prod d_j); compress-before-carry (a register whose later uses see only r outcomes needs ceil(log2 r) wires) | penrose §6.4 l.1055-1095, l.1463; hayashiyus p15 (weighted-edge refinement), p6 Ex 3 | NEW (test design) | made exact as the **fiber test**: a set D of d wires can be re-encoded into d-1 iff r_D = max # inputs per value of the other wires <= 2^(d-1). Measured for the exponent flags: r_D = 2^d (section 7.1). |
| A4 | Eckart-Young: relative error <= eps implies rank >= (1-eps^2)N | penrose §10.4 l.1600-1614; zeta cor:vsmallonly 6991; perelmanai p.53 | NEW-closes | about 20.6-21.6 qubits for a unitary oracle: trivial. |
| A5 | cut-rank blindness: little Coppersmith-Winograd U has every cut rank = d like D_ABC(d), yet P(U) <= log2(d-1)+1.5 log2 3 < 1.5 log2 d | kishi G11/G12 (main.tex:303-334); perelmanai p.21, p.31, p.43; zeta ex:lUY 4536, ans.9 6299, prop:llimit 3902, ex:vline 7008; hayashiyus p19; unaoya #ex:cut-gap, #ex:at-switch | NEW (warning) | GF(2) capacity, care-set degree and rank/2 are linear or cut-type certificates. They cannot see case-split or nonlinear re-encodings. Hence width needs the fiber test plus paid synthesis, not rank. |

### B. Rank transfers between rings (bounds: matrix / flattening rank)
| # | statement | locations | status | on D1560 |
|---|---|---|---|---|
| B1 | rank_Q(Z) >= rank_F2(Z mod 2): an odd minor lifts; Z = I_r mod 2 implies rank r | zeta prop:lmod2 4651, prop:detodd 4785, cor:vmod2 6986; perelmanai Prob/Sol 8.1 pp.55/114, p.77, p.80, p.97 (J_q <= H), Sol 16.2 p.122; penrose §10.1 l.1545-1565; unaoya #ex:at-parity (Lean Parity) | RESTATE | the 33 rotation planes (F2 rank 33) have real rank >= 33. Real rank 34/34 and the LP certificate are already known. |
| B2 | ATG Thm 2.1: Y = Z + G + E with Z in 2^-b Z, G in 2^q Z, norm(E)_F <= eps norm(Y)_F, q >= 1 gives R >= (1-eps^2) r (q - log2(1+eps/sqrt(1-eps^2)))/(q+b). Reader variant: R >= (qs - v2(det M_s))/(q+b) | zeta thm:lmat 4667, thm:vrank 6876 (proof 6924-6976, numbers 6892, ex 7027/7039); perelmanai Thm 8.2 p.54 (pp.51-55, Sol 8.2 p.114); unaoya #thm:at-identity (Thm 8), #thm:at-cut (Thm 13); kishi P1 (main.tex:457-518); hayashiyus p22 | NEW-n/a | the phase is mod 1, so whole turns are G in 2^0 Z and q = 0: vacuous. The error is Frobenius, not per-x. It bounds rank, not paid. |
| B3 | Hadamard / product-formula determinant bounds: sum_p v_p(det A) log p <= r log(norm(A)_F/sqrt r); adelic comparison for integer matrices | zeta prop:detpf 5108, prop:vhad 6817; perelmanai p.53, Thm 13.3 p.79-80 | NEW-n/a | no target in the circuit |

### C. Multiplicative / tensor rank of bilinear and multi-output maps (bounds: #AND of carry-free bilinear pieces)
| # | statement | locations | status | on D1560 |
|---|---|---|---|---|
| C1 | tensor rank >= every flattening rank; rank(T) <= r iff T <= D_S(r); spectral point phi(T) <= rank | zeta cor:lsandcut 3875, prop:lRunit 3466; perelmanai Thm 2.2 p.19, Prob 1.4 p.18, p.33; hayashiyus p16; kishi G6 | RESTATE | the window-rank bounds already used for isqrt stages 2..10 |
| C2 | pencil / substitution: if the span of the slices contains <= 1 rank-1 matrix, rank >= 3 (W, truncated addition) | zeta prop:lWrank 3483; perelmanai Prob 3.2 p.27, Sol 3.2 p.109, Prob/Sol 5.4 pp.37/111 | NEW-closes | a multi-output bilinear AND bound beyond the single-form rank/2. Useful only to close pieces with >10 inputs. The only such piece found, the q17 4:1 selector, is already closed at 3 products per quadruple (FACTS_ROUND2). |
| C3 | 2-bit addition needs label 3 over R (4 with nonnegative coefficients); polynomial addition needs m+n-1; truncated addition needs 3 terms | perelmanai Thm 3.1/3.2 pp.24-25, Prob 3.2 p.27 | NEW-n/a | over R; carries are not bilinear |
| C4 | rank is not multiplicative (W⊗W has rank 7 < 9); sum and product rules for rank | unaoya #int:three-sites; zeta note 4078, cor:lsubmul 3476; perelmanai Prob 6.4 | NEW-n/a | background |

### D. Sum / selector rules (bounds: price of a sum of m pieces)
| # | statement | locations | status | on D1560 |
|---|---|---|---|---|
| D1 | H(sum_{nu<=m} T_nu) <= max H(T_nu) + Delta(S) log2 m | hayashiyus p19 Lemma 1 (4.1); zeta prop:lPprop 4511; perelmanai Thm 5.2 p.34, p.9, p.56; kishi G10 (main.tex:294-300); unaoya #int:eg-sum-bound, #int:at-wires, abc #thm:abc-menu | NEW-n/a | in our model the paid of a case split is the *sum* over branches, never the max. Its only use is as the formal reason behind A5. |

### E. Two-error / asymptotic wire bounds (bounds: wire cost P of tensor powers)
| # | statement | locations | status | on D1560 |
|---|---|---|---|---|
| E1 | ATG Thm 1.1: (1-alpha-beta)(P(Y)-P(Z)) <= (alpha+beta) diam(S) log2 D_Y + Delta(S) log2 3, with alpha = log2(1+3 eps), beta = b/(b+q) | kishi G8 (main.tex:256-267; the guide misprints it, D1); zeta thm:lmain 4819; perelmanai Cited 9.2 p.57; hayashiyus p22 Thm 2; unaoya #thm:at-two-error (Thm 17) | NEW-n/a | at n = 1 the slack Delta log2 3 = 2.38 bits swamps everything; q = 0 for us |
| E2 | Cor 1.2: liminf P(Z_n)/n >= w(Y). Congruence case: P(Z) >= w(Y) if Z = Y mod 2. Thm 16.1 | all six; zeta cor:lasymp 4836, cor:lcongr 4847; perelmanai Thm 9.3 p.58; kishi P4 (main.tex:2030-2064) | NEW-n/a | asymptotic, and wire cost not paid |
| E3 | modular comparison, refined two-error (Thm 8.1), arithmetic transfer (Thm 16.x), adelic comparison, slice-rank bound sr >= d^(1/2-9t/2)/27 | perelmanai Chs 10-13; zeta App C; unaoya AT/AD pages | NEW-n/a | background |

### F. Error-budget tools (bounds: phase error, tails)
| # | statement | locations | status | on D1560 |
|---|---|---|---|---|
| F1 | abs(p(z)-p(z')) <= M D R^(D-1) abs(z-z') for deg-D polynomials with sum abs(a_j) <= M | perelmanai Prob/Sol 11.3 pp.71/117 | NEW (generic) | a quick screen for truncations, e.g. squaring 1-e+e^2. Exact full replay already certifies margins, and precision is binding (one LSB of the div#3 dividend moves the phase 4.1-8.8x the margin), so it adds no number. |
| F2 | binomial tails: sum_{j>ln} C(n,j) eps^j (1+eps)^(n-j) <= [2^-l (1+3eps)]^n; sum_{j<=rho t} C(t,j) <= 2^(t h(rho)) | perelmanai p.62, Sol 10.1 p.116, Prob 11.4 | NEW (generic) | none |
| F3 | truncated reciprocal: 0 <= 1 - 3^n floor(2^K/3^n)/2^K < 3^n/2^K | unaoya #ex:at-dyadic-third (Lean DyadicThird) | NEW (generic) | none |
| F4 | p^k divides a implies p^(k(m-j)) divides C(m,j) a^(m-j): high-valuation terms vanish mod 1 | unaoya abc #lean-BinomialDivisibility; perelmanai pp.10-11, 51, 62 | RESTATE | current mod-1 practice. Its only actionable form is attack R2. |

### G. Constructions
| # | statement | locations | status | on D1560 |
|---|---|---|---|---|
| G1 | Karatsuba (3 products), Toom-Cook / Lagrange interpolation (m+n-1), Strassen 2x2 in 7 | perelmanai Thm 3.1/3.2 pp.24-25 (p.25: Lagrange fails over F2); zeta 5909-5950 | NEW-n/a | the operands are 7-14 bits and carries cost Toffolis, so there is no gain. The diagonal of squaring is already free. |
| G2 | negative coefficients save a term; parity tensor rank 2 (needs 1/2); symmetrization; border-rank degeneration | perelmanai p.23, Sol 3.1 p.109, Sol 5.5 p.111, Thm 5.5 p.36; unaoya EG Lemma 59 | NEW-n/a | needs char != 2 or an infinite field |
| G3 | rank-one impostor Z_ij = M^(i-j): insert a huge term divisible by 2^q and pay with b fractional digits | zeta ex:ltwobytwo 4634, ex:rankone 4803; perelmanai pp.10-11, p.52, Sol 12.4 p.118; hayashiyus p21 WP6; kishi G13; unaoya #ex:at-drop | RESTATE (wrap) | whole-turn terms are free. This applies only after the last non-ring stage (div#3) and only to products whose phase effect is a whole number of turns. Tested as attack R2. |
| G4 | round the factors, not the entries (keeps rank 1) | perelmanai p.68 remark | NEW (generic) | truncate operands rather than products. Already the design pattern. |
| G5 | relay / tree: D_xz <= D_xy ⊗ D_yz; a tree of wires gives GHZ | zeta prop:ltri 4145, prop:ltree 4303; perelmanai Thm 1.3 p.17 | RESTATE | the multi-hop relay of Opening 3. Closed by measurement: P is out of span at 9085/9086/9146 (`r2/relay116`). |
| G6 | recompute vs transfer; tile network (boundary determines volume) | zeta Ch18 6056-6065; perelmanai pp.62-63 | NEW (idea) | the evict-and-rebuild trade of section 4 |

### H. Planar / spectral machinery
Mean width Delta(I), spectral points, Strassen duality, CAT(0), copy-label and transport inequalities, omega = 9/4,
heights. These are in all six sources. There is no counterpart in our model (free SWAP means no geometry), so they
are background only.

## 3. New vs used, in one list
* **Already used** (brief): GF(2) affine capacity; care-set degree with MC >= deg-1; symplectic rank/2; exhaustive
  AND search for <= ~10 inputs; the angle LP with dual certificate; the rotation-plane rank.
* **Restatements:** B1, C1, F4, G3, G5.
* **New, but they do not apply to this model:** B2, B3, C3, C4, D1, E1-E3, G1, G2, H.
* **New and usable, but they only close or guide a test:**
  * A1: width >= 22; it is information-only.
  * A2: 14.42 redundant wire-bits per slice.
  * A3: the fiber test r_D <= 2^(d-1).
  * A4: trivial.
  * A5: a warning that linear certificates do not cover re-encodings.
  * C2: the pencil bound.
  * F1-F3: generic error tools.
* **New and producing a cheaper construction: none.**

## 4. Mapping onto the circuit blocks
Block op ranges are **approximate**. I matched D1560's cumulative paid (`per_tof_d1560.json`) to the old parent's
block census, scaled by 621/627. Capacity-0 runs are zero-branch, from `quick/capacity_d1560_zero.json`.

| block (ops, approx.) | paid | cap-0 runs / ops | what the toolkit says here |
|---|---|---|---|
| normalization [0, ~480) | ~26 | 1 / 60 (312..371) | computes the L-flags. At op 927, q13/q17/q26/q28 are functions of L only (A3 test: irreducible). A1 gives 22. |
| isqrt [~480, ~2550) | ~115 | 1 / 19 | C1/C2: already at window-rank bounds, with no stage merge (closed) |
| div#1 [~2550, ~4240) | ~97 | 45 / 358 | nothing new. B2 is vacuous (q = 0). |
| div#2 [~4240, ~6290) | ~121 | 0 / 0 | Opening 2's free wires are here. Measured paid [4418, 6519) = **123.0**, not the "about 240" in FACTS_ROUND2. Round 2: no shared product (`r2/freewire`). |
| squaring [~6290, ~7190) | ~56 | 15 / 73 | G1: no Karatsuba gain at these widths. F1 is only a screen. |
| bridge + div#3 [~7190, ~11320) | ~206 | 135 / 637 | the last non-ring stage before the rotations. Wrap (G3/F4) cannot cut above it except for whole-turn-invisible products (attack R2). Piece 7373..7399 is closed by `r2/piece7373`: 0 of 22,414,680 programs. |
| idle [12000, 15800) | 0 | - | - |
| rotations + q17 mux [15800, 18300) | 112.6 | 25 / 452 | C2 closure only (4:1 selector, 3 products per quadruple). The parked q24/q34/q29 are read by conditional CZ (section 7.3). |
| mirror [18300, 52000) | 653.1 | 93 / 862 | must restore exactly, so wrap does not apply. The flags q13/q17/q28 are read there by conditional CZ repays (b474/b514/b512/b293). |

## 5. Width: can 35 wires be enough?

**Lower-bound side (sources).** The cut/flattening bound (A1) is the only width inequality in any of the six sources.
It gives 22: the 22 wires of x carry 21.58 bits at every slice. There is no pebbling, space-time trade-off,
uncomputation schedule or measurement-based uncomputation anywhere. Every reader grepped for these. So **nothing
in the sources can prove that 35 is impossible**, and nothing in them constructs it.

**Construction side (ours, not the sources').**
* *Eviction ("spooky pebble") move.* HMR the wire holding v (free; it leaves the debt (-1)^(m v)). Rebuild v later,
  then apply Z^m to cancel the debt (free). The extra cost is the rebuild only.
* *Legality.* v must be a function of the other 35 wires at the rebuild point t1. Over an idle span this is also
  sufficient: the other wires at t1 are a function of the other wires at every earlier t in the span, so every
  intermediate HMR stays legal without v.
* *Price.* The rebuild costs >= MC of v on the care set (>= 1 if non-affine, >= 2 if non-quadratic, >= 3 if
  non-cubic). Every read of v inside the span (any branch, including CZ/Z/CCZ/Z_POW) must be relocatable:
  * a single-wire diagonal read moves freely;
  * a CZ read moves freely only if its partner is unmodified on one side;
  * otherwise the read needs the value, which costs paid gates.
* *Compression move (A3).* Replace an idle set D of d wires by d-1 wires. This needs r_D <= 2^(d-1), and costs one
  encode plus one decode.

**What the measurements say (D1560, zero branch unless stated).**
* Capacity 0 holds at 2,461 ops in 315 runs, from op 312 to op 47,702. The ones branch has 2,666 ops in 321 runs,
  seed 1 has 2,511 in 319 (`quick/capacity_*.out`). A 35-wire circuit must cover all of them in every branch.
* The three wires idle across the long spans are the exponent flags. In (926, 9084) nothing touches them in any
  branch; that span holds 192 runs. In (17652, 48263) only conditional CZ repays touch them; that span holds 97
  runs. My probe (7.1) shows they are irreducible: no eviction and no compression of any subset. **So 289 of the 315
  runs cannot be fixed by the long-lived wires, and need many short evictions instead.**
* The lead's exact rebuildability test (`quick/determined_all.py` -> `quick/evict_cover_det.json`) finds 450 of 890
  parked scratch value-instances rebuildable. Stretches 27179..27192 and 47669..47702 have no rebuildable scratch
  value.
* The minimum-cost cover by DP over those instances (7.2): **>= 56 paid** with 39 evictions, using lower bounds only
  and with the 2 uncovered stretches skipped. With non-relocatable reads charged at trigger probability it comes to
  83.5 with 45 evictions; that figure is an estimate, not a bound. 56 > 46.4 holds for scratch values only and for
  the lead's touch model; see the next two bullets.
* Adding the x-register values that census skipped (7.4). The determinedness of 95 x-register instances is known:
  91 tested exactly here, plus 4 refuted in 7.1. 8 of them are rebuildable. The lower bound becomes **>= 47.0 paid
  with 35 evictions**. Stretch 47669..47702 (34 capacity-0 ops) stays uncovered in this model: its 16 parked wires
  (5 scratch, 11 x-register) are all undetermined at their next use.
* **Correction to that model (7.5):** it counts any zero-branch modifying op as a use. Four kinds of "use" are
  wrong:
  * **HMR.** An idle value whose next op is the circuit's own HMR is provably determined at that HMR (otherwise its
    phase debt could not be repaid in the non-zero branches). Moving the HMR before the stretch frees the wire with
    no rebuild. There are 56 such instances. Counting them at 0 gives **>= 40.0 paid, 37 evictions**. That is below
    46.4.
  * **SWAP and X** are relabels.
  * **CX/CCX targets** can be applied to an absent value as formula updates. There are 1,033 CX-target ends among
    the instances.

  Every one of these refinements can only lower the bound further. Diagonal reads push the other way. For example,
  run 47669..47702 is coverable by the value that SWAPs carry q34 -> q30 -> q25 (idle from 47575, HMR at 47797,
  determined at every state of the run). But 49 CZs (and 1 Z) read q25 at 47710..47796, many of them conditional or with
  partners modified inside the run, so it would have to be rebuilt right after the run.
* **Status: open.** Lower bounds no longer exclude 35 wires on this schedule, and no construction exists. Real
  costs exceed every lower bound used here.

**What is not excluded.**
* (i) Op-level covers that split a capacity-0 run between two values.
* (ii) Rebuilding at a cheaper op boundary between the end of the run and the next use. The class was measured only
  at the next use.
* (iii) A re-schedule that shortens lifetimes.
* (iv) A different arithmetic with a smaller working set.

None of these comes from the sources. A1 says only that they are not information-impossible.

## 6. Ranked attacks (expected gain x probability)

**R1. 35 wires by op-level eviction with a free choice of rebuild point.**
* Basis: A1 (only >= 22 is forced), A5 (rank certificates do not exclude it), and MC >= deg-1 for the rebuilds.
* Gain if it works: 1,625 - 35*dpaid cost, positive iff dpaid < 46.4. Each paid saved below 46.4 is worth 35 cost.
  For example, dpaid = 40 gives +225 cost, about +0.044 points.
* What the bounds allow: the optimistic stretch-level lower bound is **40.0** (HMR drops free, reads ignored).
  That leaves only 6.4 paid of headroom. It must absorb all of these:
  * rebuilds above deg-1;
  * diagonal reads that cannot be relocated (+27.5 estimated on the scratch-only cover);
  * handoffs;
  * the other branches.
* Probability: low (~5-10% that a cover below 46.4 exists at all; lower that it survives the full check).
* **First measurement:** redo the lazy DP of `xinst_iter3.py` in a **value-tracking model**:
  * values move with SWAP/X;
  * CX/CCX targets become formula updates;
  * a span is cut at the first control use, or at a diagonal read in **any** branch whose partner is modified on
    both sides;
  * a span ending in HMR, with no such read, costs 0;
  * otherwise the cost is the minimum projection class over every op boundary from the end of the covered run to
    the cut (affine counts 0);
  * covers are split at op level.

  Start with the 37 evictions of the 40.0 cover and run 47669..47702.
* **Kill:** that value-tracking lower bound is >= 46.4 paid, or some capacity-0 op in the zero/ones/seed1 branches
  has no candidate.

**R2. Forward single-deletion / whole-turn scan** (the only actionable form of the two-error principle: "divisible
error is free").
* Basis: G3/F4 (perelmanai pp.10-11, 51, 62; unaoya BinomialDivisibility; zeta def:ldecomp 4617; hayashiyus WP6
  p21).
* Gain: ~2 paid per hit (the forward op plus its mirror twin), = 72 cost.
* Probability: low. The angle LP is optimal and precision is binding.
* **First measurement:** for each of the 621 forward paid ops (all unconditional), replay with that op deleted. A
  replay takes ~1 s (`xwire_det.py` replay: 1 s). Compute Δφ(x) mod 1 on all inputs and report max |Δφ|/tol and
  the new min_margin. Only [3513, 4418) of the old parent was ever scanned (87 CCX, all failed).
* **Kill:** no op with Δφ ≡ 0 mod 1. Also no op whose new min_margin falls by less than 2^(72/166) = 1.35x while it
  stays within tolerance; otherwise the margin loss eats the 72.

**R3. Compression of idle sets at the uncovered runs (fiber test A3).**
* Gain: it enables R1.
* Probability: low. The flags already fail.
* **First measurement:** r_D for every idle pair and triple at 27179..27192 and 47669..47702, x-register included.
* **Kill:** r_D = 2^d for all of them.

**R4. Pencil bound (C2) for multi-output quadratic pieces with >10 inputs.**
* Gain: 0 paid. It closes questions and saves search time.
* **First measurement:** compute the slice-pencil rank-1 count for each remaining multi-output piece above
  exhaustive size.
* **Kill:** not applicable. It is a closure tool.

**R5. Margin via error tools (F1-F3).**
* Gain: 166 cost per margin doubling, but the margin is set by binding arithmetic precision. The angle LP ceiling is
  x10.56 = 566 cost, and reaching it needs more precise arithmetic, i.e. paid.
* Probability: ~0 from these sources.
* **Kill:** already met. Exact replay supersedes the bounds.

Closed today, with these exact facts behind them:
* evicting or compressing q13/q17/q28 (7.1);
* every eviction of q28 at 9085, 13205 and 48263, and of q25 at 391 (lead, `determined_probe.json`);
* evict-at-next-use in the lead's touch model (>= 47.0, infeasible at 47669..47702; 7.2, 7.4). This is **not** a
  closure of 35 wires: with HMR drops the bound is 40.0 < 46.4 (7.5).

## 7. Measurements behind the new numbers

### 7.1 Exponent flags are irreducible
Script: `atg/synth_probe/xwire_det.py`, with output in `xwire_det.out`. It runs one exact replay of all 3,133,452
inputs, uses invsim pre-op snapshots, and takes 31 s. I
checked with a grep of every op that **no op in any branch touches q13, q17 or q28 inside (926, 9084)**. In
(17593/17652, 48263/48264), only conditional CZ repays touch them.

As functions of L = floor(log2 x), for L = 0..21:

| wire, op | values for L = 0..21 | reading |
|---|---|---|
| q13 at 927/9084 | 1111111100110011001100 | |
| q17 at 927/9084 | 1111111111000011110000 | |
| q28 at 927/9084 | 1111111111111100000000 | [x < 2^14] |
| q26 at 927 | 1111110000000000000000 | [x < 2^6] |
| q13 at 48263 | 0011001100110011001100 | bit 1 of L |
| q27 at 48263 | 0101...01 | bit 0 of L |
| q28 at 48263 | 0000001111111100000000 | |
| q29 at 48263 | 1111110000000000000000 | |

* Joint values of (q13, q17, q28): all 8 occur (counts 2,084,877 / 786,432 / 196,608 / 49,152 / 12,288 / 3,072 /
  768 / 255 at 9084).
* Fiber sizes r_D at 927, 9084 and 48263: 2, 2, 2 for the single wires; 4, 4, 4 for the pairs; 8 for the triple.
  So r_D = 2^|D| for all 7 subsets, and none is determined or compressible.
* At 48264 the pattern is the same (q13+q28 has r = 3 > 2).
* Side result at 9084: q16, q22, q24, q30, q34 and q35 are determined by the others; q25/q31/q29 nearly are (3/6/16
  clashing pairs). 9084 is not a capacity-0 point.
* The product computed at 9084-9085, q13·q17·q28, equals [L <= 7] = [x < 256], which is the 116 -> 9085 duplicate.
  It is degree 3 on a care set where all 8 joint values occur, so 2 ANDs is optimal from these flags.

### 7.2 Cover lower bound over the lead's rebuildable scratch values
Script: `atg/synth_probe/cover_audit.py`. It is light, with no replay, and reruns in a few seconds. It reads
`quick/evict_cover_det.json`, `quick/lifetimes_d1560.json` and `ops_d1560.txt`.
* 450 rebuildable instances: class 1 (sampled-quadratic, so >= 1) 111, class 2 (non-quadratic, exact, so >= 2) 339.
  Lower bound 3 for the six proven non-cubic.
* Non-relocatable reads per instance (any branch): 0 for 330, 1-9 for 100, >= 10 for 20.
* The DP over the 315 stretches, with the 2 uncovered ones skipped, gives **>= 56.00 paid / 39 evictions**. With
  reads charged at 0.5 (conditional) or 1 (unconditional) per read, it gives 83.50 / 45; that figure is an estimate.
* Note on soundness. The 56 is a lower bound for *stretch-level* covers that rebuild at the next use. Class 0/1
  labels come from a 16,384-input projection: a miss is exact, a hit is not. q25@391 was "quadratic" there, but it
  is not even determined (3,072 clashing pairs).

### 7.3 Lifetimes ignore diagonal and other-branch reads
`quick/lifetimes_d1560.py` builds touches from the invsim hook, which fires only for modifying ops (`invsim.py:32`
`_MODS`, `:147`), and only in the zero branch. A text scan of `ops_d1560.txt` over all ops finds:
* q24 over (13212, 18232) is read at 16118, 16139, 16306, 16333, 16420, 16577 and 16753 (CZ if b474; the partner
  is modified on both sides) and at 16761 (Z, relocatable).
* q34 over (13227, 17690) has 4 non-relocatable reads.
* q29 over (13220, 18214) has 10.
* q33 over (9357, 15868) is read by unconditional CZs at 9437-9609.

### 7.4 x-register values (the lead's census skipped them)
`quick/evict_cover.py` skips parked x-register wires (`if p['x'] ... continue`). There are **1,438** x-register
value-instances spanning at least one capacity-0 stretch, at 1,343 distinct rebuild points.

The scripts are in `atg/synth_probe/`; each replay takes about 1 s:
* **`xinst_fast.py`** (replay + projection). None of the 1,438 is affine on the projection, and a miss is exact, so
  each costs >= 1. If every x-register instance were rebuildable, the optimistic lower bound would be 6.0 paid. That
  optimum relies on q13 at 9084 and 48263, which 7.1 refutes.
* **`xinst_iter.py`** (lazy and exact). Loop: run the DP, test the x-register instances the optimum uses for
  determinedness on all inputs, drop the refuted ones, repeat. After 11 rounds the lower bound is 43.0 paid. 77
  instances were tested (7 ok, 70 bad), and 47669 is uncovered.
* **`xinst_iter2.py`** (adds the quadratic test for the instances used; a miss is exact). 14 more were tested for
  determinedness (1 ok) and 8 for quadratic: q14@7300, q7@27223 and q19@30235 are class 1; q7@9034, q16@9289,
  q7@21010, q10@36217 and q9@9033 are class 2.

**Final: >= 47.0 paid, 35 evictions (5 of them x-register), stretch 47669 uncovered.**
* Typical refutations: x-register wires in the mirror at 47669 have 1.4-1.6 million clashing pairs, e.g.
  q0@48909 1,435,653 and q5@48344 1,564,672.
* The full list of tested instances is in `xinst_iter_tested.json` and `xinst_iter2.out`.

What this bound does **not** cover:
* op-level covers that split one capacity-0 run between two values;
* rebuild points other than the next use;
* re-scheduling.

It also ignores reads. Charging them would only raise it.

### 7.5 Free HMR drops, run 314, and why the bound is not a closure
**`atg/synth_probe/xinst_iter3.py`** reruns the 7.4 algorithm with one change: instances whose next op is an HMR
cost 0.
* Why they are free: the circuit repays each HMR debt correctly in every branch, so the measured value is a function
  of the remaining wires at that time. By monotonicity it is also a function of them over the whole idle span.
* End ops of the 1,888 instances (450 rebuildable scratch + 1,438 x-register): CX-control 585, CX-target 1,033, CCX 85, X 101, HMR 56, CSWAP 8, SWAP 20.
* Result: **>= 40.0 paid, 37 evictions** (9 lazy rounds, about 1 min); stretch 47669 is still uncovered in that
  model. See `xinst_iter3.out`.

**`atg/synth_probe/run314_det.py`** (exact, 35 states, 300 s) checks every state before ops 47669..47703.
* At every state, 19 wires are determined by the other 35.
* At every state, at least 17 of them are not used by that op.
* The parked wires (q0, q2-q6, q10, q11, q13, q17, q19, q22, q28, q29, q32, q33) are never among them.
* The run is one CCX followed by CX/SWAP shuffles. The value moved by SWAP q34 -> q30 (47680) -> q25 (47698) is
  idle from 47575 to its HMR at 47797, but CZ ops read q25 at 47710-47796:
  * 5 unconditional, at 47745, 47748, 47750, 47753 and 47754;
  * the rest conditional on b474/b514/b512/b294.

Summary of the width bound:
* lead's touch model: 47.0;
* HMR drops free: 40.0;
* SWAP/X relabel, CX-target updates and earlier rebuild points: not checked; they can only lower it;
* reads, real AND counts, handoffs and other branches: not checked; they only raise the real cost.
