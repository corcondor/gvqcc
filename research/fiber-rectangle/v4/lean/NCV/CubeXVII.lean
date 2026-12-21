import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Data.List.OfFn
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic.Abel

/-!
# Gowers moments from sum matrices

Fixing the first row of a rectangle leaves three free variables: a base point
and two increments. This identifies the Gram square trace with a two-dimensional
cube sum, and averaging over earlier increments gives every order at least two.
-/

noncomputable section
namespace NCV.CubeXVII

open Finset Matrix
variable {G : Type*} [AddCommGroup G]

/-- Multiplicative difference in direction `h`. -/
def D (h : G) (f : G → ℂ) (x : G) : ℂ := f (x + h) * star (f x)

/-- Take differences from left to right, starting with `f`. -/
def derived (f : G → ℂ) (hs : List G) : G → ℂ := hs.foldl (fun g h => D h g) f

/-- A matrix constant along the fibres of addition. -/
def W (f : G → ℂ) : Matrix G G ℂ := Matrix.of fun x y => f (x + y)

/-- The alternating product on a rectangle of the sum matrix. -/
def corner (f : G → ℂ) (x y x' y' : G) : ℂ :=
  f (x + y) * star (f (x' + y)) * star (f (x + y')) * f (x' + y')

/-- At fixed first row the corner coordinates are equivalent to cube coordinates. -/
def coordinates (x : G) : G × G × G ≃ G × G × G where
  toFun p := (x + p.1, p.2.1 - x, p.2.2 - p.1)
  invFun q := (q.1 - x, q.2.1 + x, q.1 - x + q.2.2)
  left_inv := by rintro ⟨y, a, b⟩; simp
  right_inv := by rintro ⟨t, h, k⟩; simp

variable [Fintype G]

/-- The redundant choice of first row contributes exactly one group-size factor. -/
theorem corner_sum (f : G → ℂ) :
    (∑ x, ∑ y, ∑ x', ∑ y', corner f x y x' y') =
      (Fintype.card G : ℂ) * ∑ t, ∑ h, ∑ k, D k (D h f) t := by
  have row (x : G) : (∑ y, ∑ a, ∑ b, corner f x y a b) =
      ∑ t, ∑ h, ∑ k, D k (D h f) t := by
    let A := fun p : G × G × G => corner f x p.1 p.2.1 p.2.2
    let B := fun q : G × G × G => D q.2.2 (D q.2.1 f) q.1
    suffices (∑ p, A p) = ∑ q, B q by
      simpa only [Fintype.sum_prod_type, A, B] using this
    apply Fintype.sum_equiv (coordinates x) A B
    rintro ⟨y, a, b⟩
    simp only [A, B, coordinates, Equiv.coe_fn_mk, corner, D, StarMul.star_mul, star_star]
    rw [show x + y + (b - y) = x + b by abel, show x + b + (a - x) = a + b by abel,
      show x + y + (a - x) = a + y by abel]
    ac_rfl
  simp_rw [row]
  rw [sum_const, card_univ, nsmul_eq_mul]

/-- Expand the two Gram entries paired by the trace. -/
theorem trace_eq_corners [DecidableEq G] (f : G → ℂ) :
    ((W f * (W f)ᴴ) ^ 2).trace = ∑ x, ∑ y, ∑ x', ∑ y', corner f x y x' y' := by
  simp only [sq, trace, diag_apply, Matrix.mul_apply, conjTranspose_apply, W, of_apply,
    sum_mul_sum]
  refine sum_congr rfl fun x _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun y _ => sum_congr rfl fun a _ => sum_congr rfl fun b _ => ?_
  unfold corner
  ac_rfl

/-- Unnormalized purity identity. -/
theorem trace_eq_cube [DecidableEq G] (f : G → ℂ) :
    ((W f * (W f)ᴴ) ^ 2).trace =
      (Fintype.card G : ℂ) * ∑ t, ∑ h, ∑ k, D k (D h f) t :=
  (trace_eq_corners f).trans (corner_sum f)

/-- Purity for the amplitude matrix `W f / |G|`; no unit-modulus hypothesis is needed. -/
def purity [DecidableEq G] (f : G → ℂ) : ℂ :=
  ((W f * (W f)ᴴ) ^ 2).trace / (Fintype.card G : ℂ) ^ 4

/-- The normalized `d`-dimensional cube sum, i.e. the `2^d`-th Gowers moment
for positive `d`. The base point and all `d` directions are independent. -/
def gowersMoment (d : ℕ) (f : G → ℂ) : ℂ :=
  (∑ hs : Fin d → G, ∑ t, derived f (List.ofFn hs) t) / (Fintype.card G : ℂ) ^ (d + 1)

/-- Split the final direction off a uniformly sampled tuple. -/
theorem sum_derived_succ (n : ℕ) (f : G → ℂ) (F : (G → ℂ) → ℂ) :
    (∑ hs : Fin (n + 1) → G, F (derived f (List.ofFn hs))) =
      ∑ hs : Fin n → G, ∑ h, F (D h (derived f (List.ofFn hs))) := by
  rw [← (Fin.snocEquiv (fun _ : Fin (n + 1) => G)).sum_comp, Fintype.sum_prod_type_right]
  refine sum_congr rfl fun hs _ => sum_congr rfl fun h _ => ?_
  rw [List.ofFn_succ']
  simp only [Fin.snocEquiv_apply, Fin.snoc_castSucc, Fin.snoc_last, List.concat_eq_append,
    derived, List.foldl_append, List.foldl_cons, List.foldl_nil]

/-- The normalized Gowers moment is the average purity over all prior differences. -/
theorem gowersMoment_eq_average_purity [DecidableEq G] (n : ℕ) (f : G → ℂ) :
    gowersMoment (n + 2) f = (∑ hs : Fin n → G, purity (derived f (List.ofFn hs))) /
      (Fintype.card G : ℂ) ^ n := by
  have hG : (Fintype.card G : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_pos.ne'
  have two (g : G → ℂ) : purity g =
      (∑ h, ∑ k, ∑ t, D k (D h g) t) / (Fintype.card G : ℂ) ^ 3 := by
    unfold purity
    rw [trace_eq_cube, pow_succ' _ 3, mul_div_mul_left _ _ hG, sum_comm]
    congr 1
    exact sum_congr rfl fun _ _ => sum_comm
  simp_rw [two]
  unfold gowersMoment
  rw [sum_derived_succ (n + 1) f (fun g => ∑ t, g t),
    sum_derived_succ n f (fun g => ∑ k, ∑ t, D k g t),
    Nat.add_assoc, pow_add, div_mul_eq_div_div_swap, sum_div]

end NCV.CubeXVII
