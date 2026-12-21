import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Algebra.Group.Prod
import Mathlib.Data.List.Sublists
import Mathlib.Data.Fintype.Basic

/-! Kernel certificates for the nine Hesse rays, labelled `3*i+j`. A point is
identified with `(i,j)` in the affine plane over the field of three elements. -/
namespace NCV.HesseXIV

/-- `(x,y)` represents `x+yω`, where `ω² = -1-ω` and `conj ω = ω²`. -/
abbrev Eis := ℤ × ℤ

def times (z w : Eis) : Eis :=
  (z.1*w.1 - z.2*w.2, z.1*w.2 + z.2*w.1 - z.2*w.2)

def bar (z : Eis) : Eis := (z.1 - z.2, -z.2)

def omegaPow (n : ℕ) : Eis :=
  match n % 3 with
  | 0 => (1, 0)
  | 1 => (0, 1)
  | _ => (-1, -1)

/-- Entry `k` of the `i`-fold right shift of `(0,1,-ω^j)`. -/
def entry (a k : ℕ) : Eis :=
  match (k + 3 - a/3) % 3 with
  | 0 => (0, 0)
  | 1 => (1, 0)
  | _ => -omegaPow (a%3)

def gram (a b : ℕ) : Eis :=
  let t := fun k => times (bar (entry a k)) (entry b k)
  t 0 + t 1 + t 2

/-- Squared norms are two, so distinct normalized overlap squares are `1/4`. -/
theorem overlaps : ∀ a b : Fin 9,
    (a = b → gram a b = (2, 0)) ∧
    (a ≠ b → times (gram a b) (gram b a) = (1, 0)) := by
  decide +kernel

def points := List.range 9

/-- Sum of the nine unnormalized outer products is six times the identity. -/
theorem tight : ∀ k l : Fin 3,
    (points.map (fun a => times (entry a k) (bar (entry a l)))).sum =
      if k = l then (6, 0) else (0, 0) := by
  decide +kernel

/-- Three distinct points are collinear iff their coordinate sum vanishes. -/
def line (a b c : ℕ) : Bool :=
  (a / 3 + b / 3 + c / 3) % 3 == 0 && (a + b + c) % 3 == 0

/-- Twice the real part of the cyclic Gram product, hence sixteen times the
real part of the trace of the product of three *normalized* ray projectors. -/
def triple16 (a b c : ℕ) : ℤ :=
  let z := times (times (gram a b) (gram b c)) (gram c a)
  2*z.1 - z.2

theorem triple_values : ∀ a b c : Fin 9, a < b → b < c →
    triple16 a b c = if line a b c then -2 else 1 := by
  decide +kernel

def isLine : List ℕ → Bool
  | [a,b,c] => line a b c
  | _ => false

def triples := points.sublistsLen 3

theorem triple_counts : triples.length = 84 ∧ triples.countP isLine = 12 ∧
    triples.countP (fun t => !isLine t) = 72 := by
  decide +kernel

def linesIn (s : List ℕ) : ℕ := (s.sublistsLen 3).countP isLine

def quads := points.sublistsLen 4

def caps := quads.filter (fun s => linesIn s == 0)

theorem quad_counts : quads.length = 126 ∧ caps.length = 54 ∧
    quads.countP (fun s => linesIn s == 1) = 72 := by
  decide +kernel

/-- Number of secants of `s` through an exterior point `x`. -/
def secants (s : List ℕ) (x : ℕ) :=
  (s.sublistsLen 2).countP (fun p => isLine (x :: p))

def outside (s : List ℕ) := points.filter (fun x => !s.contains x)

def center (s : List ℕ) := 3 * ((s.map (· / 3)).sum % 3) + s.sum % 3

/-- Each cap has one exterior center on two secants. Each of the other four
exterior points lies on exactly one secant. -/
theorem cap_secants : caps.all (fun s =>
    (outside s).length == 5 && (outside s).contains (center s) &&
    (outside s).all (fun x => secants s x == if x == center s then 2 else 1)) = true := by
  decide +kernel

def witness := [0,1,3,4]

theorem witness_data : linesIn witness = 0 ∧ center witness = 8 ∧
    outside witness = [2,5,6,7,8] ∧ (outside witness).map (secants witness) = [1,1,1,1,2] := by
  decide +kernel

def translate (t a : ℕ) := 3 * ((t/3 + a/3) % 3) + (t + a) % 3

/-- Translating by `(r,s)` acts by a cyclic shift by `r` followed by the
phase diagonal `diag(1,ω^s,ω^(2s))`, up to an explicit column phase. -/
theorem covariance : ∀ t a : Fin 9, ∀ k : Fin 3,
    times (omegaPow (t.val % 3 * k.val)) (entry a ((k.val + 3 - t.val/3) % 3)) =
    times (omegaPow (t.val % 3 * (a.val/3 + t.val/3 + 1))) (entry (translate t a) k) := by
  decide +kernel

/-- Unnormalized frame operator on a subset. -/
def frame (s : List ℕ) (k l : ℕ) : Eis :=
  (s.map (fun a => times (entry a k) (bar (entry a l)))).sum

/-- Three coefficients `(e₁,e₂,e₃)` of `X³ - e₁ X² + e₂ X - e₃`,
using principal minors and expansion along the first row. -/
def coefficients (s : List ℕ) : Eis × Eis × Eis :=
  let m := frame s
  let minor := fun i j k l => times (m i k) (m j l) - times (m i l) (m j k)
  (m 0 0 + m 1 1 + m 2 2,
   minor 0 1 0 1 + minor 0 2 0 2 + minor 1 2 1 2,
   times (m 0 0) (minor 1 2 1 2) - times (m 0 1) (minor 1 2 0 2) +
   times (m 0 2) (minor 1 2 0 1))

/-- For four omitted rays the cubic is `(X-2)((X-3)²-3)` in the cap case,
and `(X-3)(X²-5X+3)` if the four points contain a line. -/
theorem quad_cubics : quads.all (fun s =>
    coefficients s == ((8,0), (18,0), if linesIn s == 0 then (12,0) else (9,0))) = true := by
  decide +kernel

/-! ## Five success rows plus one failure row

In this section `(z,w)` denotes `z + √3 w` over the Eisenstein integers.
The success coefficients below are **three times** the coefficients of the
normalized ray projectors. Thus the residual matrix is scaled by six. -/

abbrev Ext := Eis × Eis

def prod (x y : Ext) : Ext :=
  (times x.1 y.1 + times (3,0) (times x.2 y.2), times x.1 y.2 + times x.2 y.1)

def conjExt (x : Ext) : Ext := (bar x.1, bar x.2)

def weight3 (a : ℕ) : Ext :=
  if witness.contains a then 0 else if a == 8 then ((0,0),(1,0)) else ((3,0),(-1,0))

def residual6 (k l : ℕ) : Ext :=
  (if k == l then ((6,0),(0,0)) else 0) -
    (points.map (fun a => prod (weight3 a) (times (entry a k) (bar (entry a l)), 0))).sum

/-- The positive pivot `2√3` times the residual is the outer product of its
last column. The residual itself has trace `6(√3-1)` in these scaled units. -/
theorem witness_rank_one : residual6 2 2 = ((0,0),(2,0)) ∧
    residual6 0 0 + residual6 1 1 + residual6 2 2 = ((-6,0),(6,0)) ∧
    ∀ k l : Fin 3, prod (residual6 2 2) (residual6 k l) =
      prod (residual6 k 2) (conjExt (residual6 l 2)) := by
  decide +kernel

/-- Uniform translation gives every label mean coefficient `(12-3√3)/27`
on its normalized projector. Relative to the SIC weight `1/3`, the success
fraction is `(4-√3)/3 = 1 - (√3-1)/3`. -/
theorem translation_total : ∀ a : Fin 9,
    (points.map (fun t => weight3 (translate t a))).sum = ((12,0),(-3,0)) := by
  decide +kernel

/-- Both characteristic polynomials force the same spectral upper bound. -/
theorem cubic_bound {x c : ℝ} (hc : c ≤ 12) (h : x^3 - 8*x^2 + 18*x = c) :
    x ≤ 3 + Real.sqrt 3 := by
  have hr := Real.sqrt_nonneg 3
  have he := Real.sq_sqrt (show (0:ℝ) ≤ 3 by norm_num)
  by_contra! hx
  have hp := mul_pos (mul_pos (show 0 < x - 2 by linarith)
    (show 0 < x - 3 - Real.sqrt 3 by linarith)) (show 0 < x - 3 + Real.sqrt 3 by linarith)
  linarith [congrArg (fun z => (x - 2)*z) he]

/-- Let `s` be the successful trace. On four omitted rays the unnormalized
frame pairs with the failure as `2(4-s)`. The failure has trace `3-s`.
The resulting spectral comparison gives the claimed success bound. -/
theorem success_bound {s : ℝ} (h : 2*(4-s) ≤ (3 + Real.sqrt 3)*(3-s)) :
    s / 3 ≤ 1 - (Real.sqrt 3 - 1) / 3 := by
  have hr := Real.sqrt_nonneg 3
  have he := Real.sq_sqrt (show (0:ℝ) ≤ 3 by norm_num)
  apply le_of_mul_le_mul_left _ (show 0 < 1 + Real.sqrt 3 by linarith)
  linarith

end NCV.HesseXIV
