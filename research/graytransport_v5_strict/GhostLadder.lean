import Std
set_option warningAsError true
set_option maxHeartbeats 0
set_option maxRecDepth 100000

namespace GhostLadder

/-- Polynomial-basis GF(2^12), reduction polynomial 0x1053.
    Concrete coefficient certificates use this exact arithmetic. -/
def gfAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    let next := if Nat.testBit a 11 then Nat.xor (2*a) 4179 else 2*a
    Nat.xor (if Nat.testBit b 0 then a else 0) (gfAux n next (b/2))

def gf (a b : Nat) : Nat := gfAux 12 a b
abbrev Poly := List Nat

def convolution (a b : Poly) : Poly :=
  (List.range (a.length + b.length - 1)).map fun k =>
    (List.range (k+1)).foldl (fun z i =>
      Nat.xor z (gf (a[i]?.getD 0) (b[k-i]?.getD 0))) 0

def eval (p : Poly) (x : Nat) : Nat :=
  p.reverse.foldl (fun v c => Nat.xor (gf v x) c) 0

def rootChunk (p : Poly) (i : Nat) : Bool :=
  (List.range 64).all fun j => decide (eval p (64*i+j) ≠ 0)

def rootless (p : Poly) : Bool :=
  (List.range 64).all (rootChunk p)

theorem rootless_sound (p : Poly) (h : rootless p = true)
    (x : Nat) (hx : x < 4096) : eval p x ≠ 0 := by
  have h1 : x / 64 < 64 := by omega
  have h2 : x % 64 < 64 := Nat.mod_lt _ (by decide)
  have a := (List.all_eq_true.mp h) (x / 64) (List.mem_range.mpr h1)
  have b := (List.all_eq_true.mp a) (x % 64) (List.mem_range.mpr h2)
  have eq : 64 * (x / 64) + x % 64 = x := by omega
  exact of_decide_eq_true (by simpa only [eq] using b)

/-- The original residuals are observed on the SHA-pinned v5 tape.
    These are coefficient certificates, not a proof of the observed
    recurrence for every possible legal syndrome. -/
def factor0 : Poly := [836,418,1]
def factor1 : Poly := [2349,3263,1]
def factor2 : Poly := [3837,3927,1]
def factor3 : Poly := [2680,1340,1]
def factor4 : Poly := [2929,3473,1]
def factor5 : Poly := [3951,3998,1]
def factor6 : Poly := [2645,3331,1]
def factor7 : Poly := [57,2101,1]
def quotient0 : Poly := [480,0,120,0,1]
def residual17 : Poly := [480,0,120,0,1]
def quotient1 : Poly := [2333,0,3706,0,1]
def residual15 : Poly := [916,0,0,0,1273,0,3586,0,1]
def quotient2 : Poly := [2750,0,2694,0,1]
def residual13 : Poly := [3346,0,2925,0,975,0,2960,0,1418,0,1156,0,1]
def quotient3 : Poly := [3203,0,0,0,1212,0,3425,0,1]
def residual9 : Poly := [3679,0,1923,0,843,0,0,0,3194,0,2871,0,1266,0,522,0,2371,0,2533,0,1]
def quotient4 : Poly := [4038,0,3032,0,1]
def residual7 : Poly := [2373,0,0,0,1782,0,3430,0,2710,0,0,0,857,0,1061,0,1243,0,1045,0,3857,0,573,0,1]
def quotient5 : Poly := [3501,0,3926,0,1]
def residual5 : Poly := [1152,0,288,0,96,0,18,0,246,0,3594,0,4057,0,745,0,2395,0,2257,0,2175,0,2163,0,2681,0,3435,0,1]
def quotient6 : Poly := [1345,0,3437,0,1]
def residual3 : Poly := [3938,0,0,0,1072,0,268,0,971,0,1028,0,1718,0,1981,0,4045,0,3041,0,2450,0,539,0,3716,0,3165,0,2977,0,6,0,1]

def factors : List Poly := [factor0, factor1, factor2, factor3, factor4, factor5, factor6, factor7]
theorem rootless_factor0 : rootless factor0 = true := by decide
theorem rootless_factor1 : rootless factor1 = true := by decide
theorem rootless_factor2 : rootless factor2 = true := by decide
theorem rootless_factor3 : rootless factor3 = true := by decide
theorem rootless_factor4 : rootless factor4 = true := by decide
theorem rootless_factor5 : rootless factor5 = true := by decide
theorem rootless_factor6 : rootless factor6 = true := by decide
theorem rootless_factor7 : rootless factor7 = true := by decide
theorem nested_17 : convolution [1] quotient0 = residual17 := by decide
theorem nested_15 : convolution residual17 quotient1 = residual15 := by decide
theorem nested_13 : convolution residual15 quotient2 = residual13 := by decide
theorem nested_9 : convolution residual13 quotient3 = residual9 := by decide
theorem nested_7 : convolution residual9 quotient4 = residual7 := by decide
theorem nested_5 : convolution residual7 quotient5 = residual5 := by decide
theorem nested_3 : convolution residual5 quotient6 = residual3 := by decide
theorem factors_product :
    factors.foldl (fun p q => convolution p (convolution q q)) [1] = residual3 := by decide
theorem enough_moments : 70 - 32 = 38 ∧ 2*17 ≤ 38 := by decide
theorem filter_cost : 22368 < 34960 ∧ 34960 - 22368 = 12592 := by decide

/-- Descending-source schedule: a shear on distinct words is its own
    inverse when the source is left unchanged.  The Boolean case also
    justifies a single CX in the routed frame. -/
def shear (a b : Bool) : Bool × Bool := (a, a ^^ b)
theorem shear_inverse (a b : Bool) : shear (shear a b).1 (shear a b).2 = (a,b) := by
  cases a <;> cases b <;> decide

/-- CRT/Bézout projection abstracted to endomorphisms of an additive
    state. If BH+AP is identity, AP kills true data, and H kills ghost,
    the same B∘H recovers true data. Algebraic hypotheses are explicit. -/
theorem bezout_projection
    (add : α → α → α) (zero : α) (H B A P : α → α) (s r : α)
    (hz : ∀ x, add x zero = x)
    (hH : ∀ x y, H (add x y) = add (H x) (H y))
    (hbezout : ∀ x, add (B (H x)) (A (P x)) = x)
    (hPs : A (P s) = zero) (hHr : H r = zero) :
    B (H (add s r)) = s := by
  rw [hH, hHr, hz]
  have h := hbezout s
  rw [hPs, hz] at h
  exact h

-- PR #394 actual rank-42 elliptic tensor. Each basis pair is checked
-- by the kernel against polynomial-basis multiplication.
def elliptic : List (Nat × Nat) := [(16,285),(2636,66),(2652,351),(3871,3465),(3892,362),(43,3299),(3519,1680),(2758,1085),(1913,685),(1071,140),(396,142),(1443,2),(3061,1468),(1256,1537),(3869,957),(417,2327),(2046,2155),(1631,380),(459,1044),(464,2075),(27,3087),(527,445),(2444,2852),(2947,2713),(1381,379),(3598,2951),(2923,3017),(1790,2245),(3324,309),(2562,834),(923,2494),(754,2738),(361,2187),(935,3114),(3246,778),(3849,1096),(308,3466),(2318,2920),(2106,3712),(659,416),(1440,2146),(1843,2760)]
def tensorEval (i j : Nat) : Nat :=
  elliptic.foldl (fun z t =>
    if Nat.testBit t.1 i && Nat.testBit t.1 j then Nat.xor z t.2 else z) 0
def tensorRow (i : Nat) : Bool :=
  (List.range 12).all fun j => tensorEval i j == gf (2^i) (2^j)
theorem tensor_size : elliptic.length = 42 := by decide
theorem tensor_row_0 : tensorRow 0 = true := by decide
theorem tensor_row_1 : tensorRow 1 = true := by decide
theorem tensor_row_2 : tensorRow 2 = true := by decide
theorem tensor_row_3 : tensorRow 3 = true := by decide
theorem tensor_row_4 : tensorRow 4 = true := by decide
theorem tensor_row_5 : tensorRow 5 = true := by decide
theorem tensor_row_6 : tensorRow 6 = true := by decide
theorem tensor_row_7 : tensorRow 7 = true := by decide
theorem tensor_row_8 : tensorRow 8 = true := by decide
theorem tensor_row_9 : tensorRow 9 = true := by decide
theorem tensor_row_10 : tensorRow 10 = true := by decide
theorem tensor_row_11 : tensorRow 11 = true := by decide
#print axioms rootless_sound
#print axioms rootless_factor0
#print axioms rootless_factor1
#print axioms rootless_factor2
#print axioms rootless_factor3
#print axioms rootless_factor4
#print axioms rootless_factor5
#print axioms rootless_factor6
#print axioms rootless_factor7
#print axioms nested_17
#print axioms nested_15
#print axioms nested_13
#print axioms nested_9
#print axioms nested_7
#print axioms nested_5
#print axioms nested_3
#print axioms factors_product
#print axioms enough_moments
#print axioms filter_cost
#print axioms shear_inverse
#print axioms bezout_projection
#print axioms tensor_size
#print axioms tensor_row_0
#print axioms tensor_row_1
#print axioms tensor_row_2
#print axioms tensor_row_3
#print axioms tensor_row_4
#print axioms tensor_row_5
#print axioms tensor_row_6
#print axioms tensor_row_7
#print axioms tensor_row_8
#print axioms tensor_row_9
#print axioms tensor_row_10
#print axioms tensor_row_11
end GhostLadder
