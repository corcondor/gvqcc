import Std

/-!
# Finite arithmetic for Schaefer–Zaslavsky Conjecture 5.1

See `v3/SIGNED_GRAPHS.md`, §§3.1–3.3. A `Graph` lists **only negative edges**;
`simple n g` checks distinctness and the convention `0 ≤ a < b < n`. The order `n`
is external to the list, so increasing it adds isolated vertices to the negative graph.

`witnesses` proves equal **evaluations of the expansion** and different finite
invariants at every order `n ≥ 8`. All closed computations are kernel-checked.
This module does not formalize the graph-theoretic interpretation of the subset
recursion, the cycle-extension count by contracting path blocks, or the implications
of the invariants for switching and relabeling. In particular `vector` is the formula,
not a second enumeration of the cycles of the ambient complete graph. `cutArithmetic`
proves the strict cut inequality given the two edge bounds, not those bounds.
-/

namespace NCV.Certificates

abbrev Edge := Nat × Nat
abbrev Graph := List Edge

def a8 : Graph := [(0,4),(1,4),(0,5),(2,5),(1,6),(2,6),(3,6)]
def b8 : Graph := [(0,4),(1,4),(0,5),(2,5),(1,6),(2,6),(4,6)]
def a9 : Graph := [(0,4),(1,5),(2,5),(0,6),(3,6),(5,6),(0,7),(1,7),(2,7),(4,7)]
def b9 : Graph := [(0,4),(1,5),(2,5),(0,6),(4,6),(5,6),(0,7),(1,7),(2,7),(4,7)]
def a10 : Graph := [(0,5),(1,6),(0,7),(2,7),(1,8),(2,8),(5,8),(6,8)]
def b10 : Graph := [(0,5),(1,6),(2,7),(3,7),(4,7),(0,8),(1,8),(2,8),(3,8),(4,8),(5,8)]
def a11 : Graph := [(0,6),(1,6),(0,7),(2,7),(3,7),(1,8),(2,8),(4,8),(5,8),(6,8)]
def b11 : Graph := [(0,6),(1,6),(2,7),(3,7),(4,7),(0,8),(2,8),(5,8),(6,8),(7,8)]
def treeA : Graph := [(0,8),(0,1),(1,2),(1,5),(2,3),(2,4),(5,6),(5,7),(8,9),(8,11),(9,10)]
def treeB : Graph := [(0,6),(0,10),(0,1),(1,2),(1,5),(2,3),(2,4),(6,7),(7,8),(7,9),(10,11)]

/-! ## Edge-subset profile -/

def addRows : List Nat → List Nat → List Nat
  | [], ys => ys
  | xs, [] => xs
  | x::xs, y::ys => (x+y) :: addRows xs ys

abbrev Table := List (List Nat)

def addTables : Table → Table → Table
  | [], ys => ys
  | xs, [] => xs
  | x::xs, y::ys => addRows x y :: addTables xs ys

/-- Remove the path at `v`, returning its far end; if absent, return `v` itself. -/
def takeEnd (v : Nat) : List Edge → Nat × List Edge
  | [] => (v, [])
  | (a,b)::ps =>
    if v == a then (b, ps)
    else if v == b then (a, ps)
    else let (w, qs) := takeEnd v ps; (w, (a,b)::qs)

/-- Branch over subsets of the remaining edges. Row `k` counts *additional* selected
edges; column `p > 0` is for `p` disjoint paths, column zero for a single cycle
(and the initial empty subset, removed later). Missing entries are zero.

`ps` holds the two ends of each current path. `interior` marks degree-two vertices
by bit position. Selecting `(a,b)` is impossible if it gives degree three. If `a`
and `b` are the ends of one path, the edge closes it: only a lone cycle is counted,
with all later edges skipped. Otherwise join the incident paths, using the vertex
itself when no path meets it, and shift the selected branch by one row. -/
def enumerate : Graph → Nat → List Edge → Table
  | [], _, ps => [List.replicate ps.length 0 ++ [1]]
  | (a,b)::es, interior, ps =>
    let skip := enumerate es interior ps
    if interior.testBit a || interior.testBit b then skip else
    let (x, qs) := takeEnd a ps
    if x == b then
      if qs.isEmpty then addTables skip [[], [1]] else skip
    else
      let (y, rs) := takeEnd b qs
      let m := if x == a then interior else interior ||| (1 <<< a)
      let m := if y == b then m else m ||| (1 <<< b)
      addTables skip ([] :: enumerate es m ((x,y)::rs))

def profile (g : Graph) : Table := (enumerate g 0 []).drop 1

/-- After dropping row zero, row `k-1` is for `k` edges. Trailing zeroes are omitted. -/
def commonTable : Table := [
  [0,11], [0,14,41], [0,14,86,61], [0,13,105,148,32],
  [0,10,92,180,66,4], [0,4,62,127,57,4], [0,0,26,52,20,1], [0,0,4,9,2]]

set_option maxRecDepth 4096
set_option maxHeartbeats 10000000

theorem profileA : profile treeA = commonTable := by decide +kernel
theorem profileB : profile treeB = commonTable := by decide +kernel

def count (t : Table) (k p : Nat) : Nat :=
  if k == 0 then 0 else (t[k-1]?.getD [])[p]?.getD 0

/-! ## Coefficients and evaluations -/

def fact : Nat → Nat
  | 0 => 1
  | n+1 => (n+1) * fact n

def binom (n k : Nat) : Nat :=
  if k > n then 0 else fact n / (fact k * fact (n-k))

def coeff (n j k p : Nat) : Int :=
  (-2 : Int)^(k-1) * (binom (n-k-p) (j-k-p) : Int) * 2^(p-1) * fact (j-k-1)

/-- Sum over `k,p ≥ 1` with `k + p ≤ j`, weighting each path-profile entry. -/
def transform (weight : Nat → Nat → Nat → Nat → Int)
    (paths : Nat → Nat → Nat) (n j : Nat) : Int :=
  ((List.range j).map fun i =>
    let k := i+1
    ((List.range (j-k)).map fun q =>
      let p := q+1
      (paths k p : Int) * weight n j k p).sum).sum

/-- Congruence for arbitrary integer coefficients, not just the cycle coefficients. -/
theorem transform_congr {p q : Nat → Nat → Nat} (h : ∀ k r, p k r = q k r)
    (weight : Nat → Nat → Nat → Nat → Int) (n j : Nat) :
    transform weight p n j = transform weight q n j := by
  rw [show p = q from funext fun k => funext (h k)]

def pathCount (g : Graph) (k p : Nat) := if p == 0 then 0 else count (profile g) k p

def cycleCount (g : Graph) (j : Nat) := count (profile g) j 0

theorem treePaths (k p : Nat) : pathCount treeA k p = pathCount treeB k p := by
  unfold pathCount
  rw [profileA, profileB]

private theorem noCycles : ∀ j, count commonTable j 0 = 0
  | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | _+9 => rfl

theorem treeCycles (j : Nat) : cycleCount treeA j = 0 ∧ cycleCount treeB j = 0 := by
  unfold cycleCount
  rw [profileA, profileB]
  exact ⟨noCycles j, noCycles j⟩

theorem treeTransform (weight : Nat → Nat → Nat → Nat → Int) (n j : Nat) :
    transform weight (pathCount treeA) n j = transform weight (pathCount treeB) n j :=
  transform_congr treePaths weight n j

/-- The right-hand side of §3.1, intended for `3 ≤ j ≤ n`. -/
def expansion (g : Graph) (n j : Nat) : Int :=
  (-2 : Int)^(j-1) * cycleCount g j + transform coeff (pathCount g) n j

/-- No cutoff on the ambient order or length; the edge lists do not include isolates. -/
theorem treeExpansion (n j : Nat) : expansion treeA n j = expansion treeB n j := by
  unfold expansion
  rw [(treeCycles j).1, (treeCycles j).2, treeTransform]

def vector (n : Nat) (g : Graph) : List Int :=
  (List.range (n-2)).map fun i => expansion g n (i+3)

def v8 : List Int := [26, 110, 336, 840, 1440, 1264]
def v9 : List Int := [38, 192, 764, 2544, 6480, 11296, 10016]
def v10 : List Int := [44, 268, 1384, 6048, 21280, 56640, 101184, 91392]
def v11 : List Int := [56, 396, 2436, 13032, 58040, 207008, 555680, 1000896, 910656]

theorem vector8 : vector 8 a8 = v8 ∧ vector 8 b8 = v8 := by decide +kernel
theorem vector9 : vector 9 a9 = v9 ∧ vector 9 b9 = v9 := by decide +kernel
theorem vector10 : vector 10 a10 = v10 ∧ vector 10 b10 = v10 := by decide +kernel
theorem vector11 : vector 11 a11 = v11 ∧ vector 11 b11 = v11 := by decide +kernel

def simple (n : Nat) (g : Graph) : Prop :=
  g.Nodup ∧ g.all fun (a,b) => a < b && b < n

instance (n : Nat) (g : Graph) : Decidable (simple n g) := by
  unfold simple
  infer_instance

theorem simplePairs : simple 8 a8 ∧ simple 8 b8 ∧ simple 9 a9 ∧ simple 9 b9 ∧
    simple 10 a10 ∧ simple 10 b10 ∧ simple 11 a11 ∧ simple 11 b11 ∧
    simple 12 treeA ∧ simple 12 treeB := by decide +kernel

/-! ## Negative triangles in increasing vertex order -/

/-- Nested Boolean inequality is XOR of the three negative-edge indicators. -/
def negTriangles (n : Nat) (g : Graph) : List (Nat × Nat × Nat) :=
  (List.range n).flatMap fun c =>
    (List.range c).flatMap fun b =>
      (List.range b).filterMap fun a =>
        if (g.contains (a,b) != g.contains (b,c)) != g.contains (a,c)
        then some (a,b,c) else none

def insertNat (x : Nat) : List Nat → List Nat
  | [] => [x]
  | y::ys => if x ≤ y then x::y::ys else y::insertNat x ys

def triangleCounts (n : Nat) (g : Graph) : List Nat :=
  let ts := negTriangles n g
  (List.range n).map fun v =>
    ts.countP fun (a,b,c) => v == a || v == b || v == c

def triangleDegrees (n : Nat) (g : Graph) := (triangleCounts n g).foldr insertNat []

theorem degrees8 : triangleDegrees 8 a8 = [7,8,9,9,11,11,11,12] ∧
    triangleDegrees 8 b8 = [7,7,9,9,11,11,12,12] := by decide +kernel

theorem degrees9 : triangleDegrees 9 a9 = [10,10,10,12,14,14,14,14,16] ∧
    triangleDegrees 9 b9 = [10,10,10,10,14,14,14,16,16] := by decide +kernel

theorem degrees10 : triangleDegrees 10 a10 = [8,8,8,12,12,16,16,16,16,20] ∧
    triangleDegrees 10 b10 = [9,9,9,11,13,15,15,15,16,20] := by decide +kernel

theorem degrees11 : triangleDegrees 11 a11 = [10,10,10,10,12,14,16,16,20,24,26] ∧
    triangleDegrees 11 b11 = [10,10,10,12,12,14,14,16,22,24,24] := by decide +kernel

private theorem insert_perm (x : Nat) (xs : List Nat) :
    (insertNat x xs).Perm (x::xs) := by
  induction xs with
  | nil => exact .refl _
  | cons y ys ih =>
    rw [insertNat]
    split
    · exact .refl _
    · exact (List.Perm.cons y ih).trans (.swap x y ys)

private theorem sort_perm (xs : List Nat) : (xs.foldr insertNat []).Perm xs := by
  induction xs with
  | nil => exact .refl _
  | cons x xs ih => exact (insert_perm x _).trans (.cons x ih)

theorem triangleSeparation :
    ¬ (triangleCounts 8 a8).Perm (triangleCounts 8 b8) ∧
    ¬ (triangleCounts 9 a9).Perm (triangleCounts 9 b9) ∧
    ¬ (triangleCounts 10 a10).Perm (triangleCounts 10 b10) ∧
    ¬ (triangleCounts 11 a11).Perm (triangleCounts 11 b11) := by
  have sep {n : Nat} {g h : Graph} (v : Nat)
      (hne : (triangleDegrees n g).count v ≠ (triangleDegrees n h).count v) :
      ¬ (triangleCounts n g).Perm (triangleCounts n h) := fun hp =>
    hne (((sort_perm _).trans hp).trans (sort_perm _).symm |>.count_eq v)
  refine ⟨sep 7 ?_, sep 10 ?_, sep 8 ?_, sep 10 ?_⟩
  · rw [degrees8.1, degrees8.2]; decide
  · rw [degrees9.1, degrees9.2]; decide
  · rw [degrees10.1, degrees10.2]; decide
  · rw [degrees11.1, degrees11.2]; decide

/-! ## Certificates for the two trees and the cut bound -/

def neighbors (g : Graph) (v : Nat) : List Nat :=
  g.filterMap fun (a,b) =>
    if a == v then some b else if b == v then some a else none

def degree (g : Graph) (v : Nat) := (neighbors g v).length

/-- The edges, in the given order, each attach one fresh vertex to a seen vertex. -/
def fresh : Graph → List Nat → Bool
  | [], _ => true
  | (a,b)::es, seen => seen.contains a && !(seen.contains b) && fresh es (b::seen)

def treeCheck (g : Graph) : Bool :=
  fresh g [0] && g.length == 11 && (List.range 12).all fun v => degree g v ≤ 3

/-- Record `(w,u,t)` when `w` has degree two and meets a leaf and a cubic vertex
`u`; `t` counts the cubic neighbors of `u`. Only `t` is compared across graphs. -/
def markers (g : Graph) : List (Nat × Nat × Nat) :=
  (List.range 12).flatMap fun w =>
    let ws := neighbors g w
    if ws.length == 2 && ws.any (fun x => degree g x == 1) then
      (ws.filter fun u => degree g u == 3).map fun u =>
        (w, u, (neighbors g u).countP fun v => degree g v == 3)
    else []

theorem treeChecks : treeCheck treeA ∧ treeCheck treeB ∧
    markers treeA = [(9,8,0)] ∧ markers treeB = [(10,0,1)] := by
  decide +kernel

theorem cutArithmetic {n s e : Nat} (hn : 12 ≤ n) (hs : 0 < s) (hle : 2*s ≤ n)
    (hdeg : e ≤ 3*s) (hedges : e ≤ 11) : 2*e < s*(n-s) := by
  by_cases h : 7 ≤ n-s
  · have := Nat.mul_le_mul_left s h
    omega
  · have h₁ : s = 6 := by omega
    have h₂ : n = 12 := by omega
    rw [h₁, h₂]
    omega

/-! ## Uniform existence of arithmetic certificates -/

/-- The two kinds of obstruction used in §§3.2–3.3. -/
def separated (n : Nat) (g h : Graph) : Prop :=
  (¬ (triangleCounts n g).Perm (triangleCounts n h)) ∨
    (12 ≤ n ∧ simple 12 g ∧ simple 12 h ∧ treeCheck g ∧ treeCheck h ∧
      ¬ ((markers g).map fun x => x.2.2).Perm ((markers h).map fun x => x.2.2))

private theorem simple_mono {n m : Nat} {g : Graph} (h : simple n g) (hle : n ≤ m) :
    simple m g := by
  refine ⟨h.1, List.all_eq_true.mpr ?_⟩
  intro e he
  have hb := List.all_eq_true.mp h.2 e he
  simp at hb ⊢
  exact ⟨hb.1, Nat.lt_of_lt_of_le hb.2 hle⟩

/-- The arithmetic witnesses cover all orders, with the same negative lists
from 12 on. This does not assume or assert the graph interpretation of `vector`. -/
theorem witnesses (n : Nat) (hn : 8 ≤ n) :
    ∃ g h : Graph, simple n g ∧ simple n h ∧ vector n g = vector n h ∧ separated n g h := by
  obtain ⟨ha8,hb8,ha9,hb9,ha10,hb10,ha11,hb11,x,y⟩ := simplePairs
  obtain ⟨s8,s9,s10,s11⟩ := triangleSeparation
  by_cases hn8 : n = 8
  · subst n
    exact ⟨a8, b8, ha8, hb8, vector8.1.trans vector8.2.symm, .inl s8⟩
  by_cases hn9 : n = 9
  · subst n
    exact ⟨a9, b9, ha9, hb9, vector9.1.trans vector9.2.symm, .inl s9⟩
  by_cases hn10 : n = 10
  · subst n
    exact ⟨a10, b10, ha10, hb10, vector10.1.trans vector10.2.symm, .inl s10⟩
  by_cases hn11 : n = 11
  · subst n
    exact ⟨a11, b11, ha11, hb11, vector11.1.trans vector11.2.symm, .inl s11⟩
  have h12 : 12 ≤ n := by omega
  obtain ⟨ca, cb, ma, mb⟩ := treeChecks
  refine ⟨treeA, treeB, simple_mono x h12, simple_mono y h12, ?_,
    .inr ⟨h12, x, y, ca, cb, ?_⟩⟩
  · unfold vector
    rw [funext (treeExpansion n)]
  · rw [ma, mb]
    intro perm
    have h := perm.count_eq 0
    simp at h
end NCV.Certificates
