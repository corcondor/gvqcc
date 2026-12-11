import Mathlib.Algebra.Ring.GeomSum
import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Vandermonde
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace GVQCC.LoewnerPhysical

open Finset Polynomial
open scoped BigOperators Matrix

variable {K : Type*} [Field K]

private theorem negTwo (h₂ : ∀ a : K, a + a = 0) (a : K) : -a = a := by
  calc
    -a = -a + (a + a) := by rw [h₂, add_zero]
    _ = a := by rw [← add_assoc, neg_add_cancel, zero_add]

private theorem cancelTwo (h₂ : ∀ a : K, a + a = 0) (a b : K) :
    (a + b) + b = a := by rw [add_assoc, h₂, add_zero]

/-- Write e_k for the *weighted* amplitude e_k*x_k under the DQI ABI. -/
def moment {r : ℕ} (z e : Fin r → K) (i : ℕ) : K :=
  ∑ k, e k * z k ^ i

def geo (n : ℕ) (x z : K) : K :=
  ∑ j : Fin n, z ^ j.val * x ^ (j.rev).val

theorem geo_boundary (h₂ : ∀ a : K, a + a = 0) (n : ℕ) (x z : K) :
    geo n x z * (x + z) = x ^ n + z ^ n := by
  have hs : geo n x z = ∑ j ∈ range n, z ^ j * x ^ (n - 1 - j) := by
    calc
      _ = ∑ j : Fin n, z ^ j.val * x ^ (n - 1 - j.val) := by
        apply Finset.sum_congr rfl
        intro j _
        rw [show (j.rev).val = n - 1 - j.val by rw [Fin.val_rev]; omega]
      _ = _ := Fin.sum_univ_eq_sum_range (fun j : ℕ => z ^ j * x ^ (n - 1 - j)) n
  rw [hs]
  simpa only [sub_eq_add_neg, negTwo h₂, add_comm] using geom_sum₂_mul z x n

def chartValue {r : ℕ} (n : ℕ) (z e : Fin r → K) (x other : K) : K :=
  ∑ j : Fin n, x ^ (j.rev).val * (moment z e (n + j.val) + other * moment z e j.val)

theorem chart_value (n : ℕ) {r : ℕ} (z e : Fin r → K) (x other : K) :
    chartValue n z e x other = ∑ k, e k * geo n x (z k) * (z k ^ n + other) := by
  simp only [chartValue, moment, pow_add, Finset.mul_sum, ← Finset.sum_add_distrib]
  rw [Finset.sum_comm]
  simp only [geo, Finset.mul_sum, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro k _
  apply Finset.sum_congr rfl
  intro j _
  ring

/-- Entry identity, including z_k = x or z_k = y. The only inverse is of
x+y, where x and y belong to disjoint cosets. -/
theorem loewner_entry (h₂ : ∀ a : K, a + a = 0) (n : ℕ) {r : ℕ}
    (z e : Fin r → K) (x y α β : K) (hx : x^n = α) (hy : y^n = β) (hxy : x+y ≠ 0) :
    (chartValue n z e x β + chartValue n z e y α)/(x+y) =
      ∑ k, e k * geo n x (z k) * geo n y (z k) := by
  apply (div_eq_iff hxy).2
  rw [chart_value, chart_value, ← Finset.sum_add_distrib, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro k _
  have hX : z k ^ n + α = geo n x (z k) * (x + z k) := by
    rw [← hx, add_comm]
    exact (geo_boundary h₂ n x (z k)).symm
  have hY : z k ^ n + β = geo n y (z k) * (y + z k) := by
    rw [← hy, add_comm]
    exact (geo_boundary h₂ n y (z k)).symm
  rw [hX, hY]
  calc
    _ = (e k * geo n x (z k) * geo n y (z k)) *
        ((x + y) + (z k + z k)) := by ring
    _ = _ := by rw [h₂, add_zero]

def hankel {r : ℕ} (n : ℕ) (z e : Fin r → K) : Matrix (Fin n) (Fin n) K :=
  .of fun i j => moment z e (i.val + j.val)

def evalRev {n : ℕ} (x : Fin n → K) : Matrix (Fin n) (Fin n) K :=
  .of fun i j => (x i) ^ (j.rev).val

/-- An explicit congruence with the original Hankel matrix. -/
theorem loewner_congruence (h₂ : ∀ a : K, a + a = 0) {n r : ℕ}
    (z e : Fin r → K) (x y : Fin n → K) (α β : K)
    (hx : ∀ i, x i ^ n = α) (hy : ∀ i, y i ^ n = β)
    (hxy : ∀ i j, x i + y j ≠ 0) :
    (Matrix.of fun i j => (chartValue n z e (x i) β + chartValue n z e (y j) α) /
      (x i + y j)) = (evalRev x * hankel n z e) * (evalRev y).transpose := by
  classical
  ext i j
  rw [Matrix.of_apply, loewner_entry h₂ n z e (x i) (y j) α β (hx i) (hy j) (hxy i j)]
  simp only [Matrix.mul_apply, Matrix.transpose_apply, evalRev, Matrix.of_apply, hankel,
    moment, geo, pow_add, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro b _
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro a _
  apply Finset.sum_congr rfl
  intro k _
  ring

theorem evalRev_det_ne_zero {n : ℕ} (x : Fin n → K) (hx : Function.Injective x) :
    (evalRev x).det ≠ 0 := by
  classical
  have hE : evalRev x = (Matrix.vandermonde x).submatrix id Fin.revPerm := rfl
  rw [hE, Matrix.det_permute']
  have hs : IsUnit ((↑(Equiv.Perm.sign (Fin.revPerm : Equiv.Perm (Fin n))) : ℤ) : K) :=
    (Equiv.Perm.sign (Fin.revPerm : Equiv.Perm (Fin n))).isUnit.map (Int.castRingHom K)
  exact mul_ne_zero hs.ne_zero (Matrix.det_vandermonde_ne_zero_iff.mpr hx)

theorem loewner_rank_eq_hankel (h₂ : ∀ a : K, a + a = 0) {n r : ℕ}
    (z e : Fin r → K) (x y : Fin n → K) (α β : K)
    (hx : ∀ i, x i ^ n = α) (hy : ∀ i, y i ^ n = β) (hxy : ∀ i j, x i + y j ≠ 0)
    (ix : Function.Injective x) (iy : Function.Injective y) :
    (Matrix.of fun i j => (chartValue n z e (x i) β + chartValue n z e (y j) α) /
      (x i + y j)).rank = (hankel n z e).rank := by
  classical
  rw [loewner_congruence h₂ z e x y α β hx hy hxy,
    Matrix.rank_mul_eq_left_of_det_ne_zero _ _ (by rw [Matrix.det_transpose]; exact evalRev_det_ne_zero y iy),
    Matrix.rank_mul_eq_right_of_det_ne_zero _ _ (evalRev_det_ne_zero x ix)]

/-- The protected pair (U,W+beta U) changes cosets in place. Applying
the same coefficient shear restores W, including zero and singular data. -/
theorem protected_chart (h₂ : ∀ a : K, a + a = 0) (u w α β : K) :
    ((w + β*u) + (α+β)*u = w + α*u) ∧ ((w + β*u) + β*u = w) := by
  constructor
  · calc
      _ = (w + α*u) + (β*u + β*u) := by ring
      _ = _ := by rw [h₂, add_zero]
  · exact cancelTwo h₂ w (β*u)

theorem padded_root (z : K) (p : K[X]) (s : ℕ) (hp : p.eval z = 0) :
    ((X^s)*p).eval z = 0 := by simp [hp]

theorem moment_recurrence {r d : ℕ} (z e : Fin r → K) (p : Fin d → K)
    (hroot : ∀ k, z k ^ d = ∑ j, p j * z k ^ j.val) (i : ℕ) :
    moment z e (i+d) = ∑ j, p j * moment z e (i+j.val) := by
  simp only [moment, pow_add, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro k _
  rw [hroot k, Finset.mul_sum, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem recurrence_unique (d : ℕ) (p : Fin d → K) (a b : ℕ → K)
    (h : ∀ i < d, a i = b i)
    (ha : ∀ i, a (i+d) = ∑ j, p j * a (i+j.val))
    (hb : ∀ i, b (i+d) = ∑ j, p j * b (i+j.val)) :
    a = b := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    by_cases hn : n < d
    · exact h n hn
    · have hn' : n - d + d = n := by omega
      conv_lhs => rw [← hn', ha]
      conv_rhs => rw [← hn', hb]
      apply Finset.sum_congr rfl
      intro j _
      rw [ih (n - d + j.val) (by have := j.isLt; omega)]

/-- Padding commutes with the high-product numerator interface. -/
theorem padded_high_coefficient (p u : K[X]) (i s : ℕ) :
    ((X^s * p) * u).coeff (i+s) = (p*u).coeff i := by
  rw [mul_assoc, mul_comm (X^s), coeff_mul_X_pow]

/-- The polynomial-side reason the unweighted rotation needs only one
constant correction. The same lower part Q is obtained on either coset
by folding the monic term against X^n+C beta. -/
theorem fold_monic (h₂ : ∀ a : K, a + a = 0) {n : ℕ} (hn : 0 < n)
    (q : K[X]) (hq : q.degree < (n : WithBot ℕ)) (β : K) :
    (X^n + q) %ₘ (X^n + C β) = q + C β := by
  have hm : (X^n+C β : K[X]).Monic := monic_X_pow_add_C _ (by omega)
  have hd : (X^n+C β : K[X]).degree = n := by
    rw [degree_add_eq_left_of_degree_lt]
    · simp
    · exact lt_of_le_of_lt degree_C_le (by simpa using hn)
  have hqc : (q+C β).degree < (X^n+C β : K[X]).degree := by
    rw [hd]
    exact lt_of_le_of_lt (degree_add_le _ _) (max_lt hq (lt_of_le_of_lt degree_C_le (by simpa using hn)))
  have hc : (C β : K[X]) + C β = 0 := by rw [← map_add, h₂, map_zero]
  apply (div_modByMonic_unique (f := X^n + q) 1 (q+C β) hm ⟨?_, hqc⟩).2
  calc
    _ = X^n + q + ((C β : K[X]) + C β) := by ring
    _ = _ := by rw [hc, add_zero]

/-- An annihilating row has one scalar carrier, even at a coordinate infinity. -/
theorem row_carrier (h₂ : ∀ t : K, t + t = 0) (a b p q : K)
    (hne : a ≠ 0 ∨ b ≠ 0) (h : p*a + q*b = 0) :
    ∃ v, (p,q) = (v*b,v*a) := by
  have hp : p*a = q*b := by
    calc p*a = p*a + (q*b + q*b) := by rw [h₂, add_zero]
         _ = q*b := by rw [← add_assoc, h, zero_add]
  rcases hne with ha | hb
  · refine ⟨q/a, Prod.ext ?_ ?_⟩
    · apply mul_right_cancel₀ ha
      rw [hp]
      field_simp
    · exact (div_mul_cancel₀ q ha).symm
  · refine ⟨p/b, Prod.ext (div_mul_cancel₀ p hb).symm ?_⟩
    apply mul_right_cancel₀ hb
    rw [← hp]
    field_simp

/-- At a point consumed by the right block the compressed carrier is
scaled by det(left). No finite-coordinate pivot is needed by this merge. -/
theorem consumed_right (h₂ : ∀ x : K, x + x = 0) (a b c d x y v : K) :
    let r := a*x + b*y
    let s := c*x + d*y
    (v*s*a + v*r*c, v*s*b + v*r*d) =
      (v*(a*d+b*c)*y, v*(a*d+b*c)*x) := by
  dsimp
  apply Prod.ext
  · calc
      _ = v*(a*d+b*c)*y + (v*a*c*x + v*a*c*x) := by ring
      _ = _ := by rw [h₂, add_zero]
  · calc
      _ = v*(a*d+b*c)*x + (v*b*d*y + v*b*d*y) := by ring
      _ = _ := by rw [h₂, add_zero]

/-- The denominator column (second column) can be extracted on mesh B
from only the right carriers, with determinant alpha+beta. -/
theorem right_denominator (h₂ : ∀ x : K, x + x = 0) (a b c d t v α β : K)
    (hdet : a*d+b*c = α+β) :
    v*(c+d*t)*b + v*(a+b*t)*d = (α+β)*v := by
  have h := congrArg Prod.snd (consumed_right h₂ a b c d 1 t v)
  dsimp at h
  simpa [hdet, mul_comm v (α+β)] using h

theorem vanishing_det (h₂ : ∀ x : K, x + x = 0) (a b u v : K) :
    (u*b)*(v*a) + (u*a)*(v*b) = 0 := by
  rw [show (u*a)*(v*b) = (u*b)*(v*a) by ring, h₂]

theorem first_leaf_det [DecidableEq K] (x t : K) :
    (if t = 0 then x else 1) * (if t = 0 then 1 else x) = x := by
  split <;> simp_all

/-- The triangular coefficient map is bijective on complete words, even for
arbitrary supplied coefficients and moments. -/
def shear (q a : ℕ → K) (i : ℕ) : K :=
  a i + ∑ j : Fin i, q (i-j.val) * a j.val

noncomputable def unshear (q a : ℕ → K) (i : ℕ) : K :=
  a i + ∑ j : Fin i, q (i-j.val) * unshear q a j.val
termination_by i

theorem unshear_shear (h₂ : ∀ x : K, x+x=0) (q a : ℕ → K) (i : ℕ) :
    unshear q (shear q a) i = a i := by
  induction i using Nat.strong_induction_on with
  | h i ih =>
    rw [unshear]
    simp_rw [fun (j : Fin i) => ih j.val j.isLt]
    exact cancelTwo h₂ _ _

theorem shear_unshear (h₂ : ∀ x : K, x+x=0) (q a : ℕ → K) (i : ℕ) :
    shear q (unshear q a) i = a i := by
  rw [shear, unshear]
  exact cancelTwo h₂ _ _

/-- A stream of reversible gate actions is undone in reverse order. This
does not equate an arbitrary KMB byte stream with its intended action. -/
theorem stream_reverse {S : Type*} (g : List (S → S))
    (h : ∀ f ∈ g, Function.Involutive f) (s : S) :
    g.reverse.foldl (fun x f => f x) (g.foldl (fun x f => f x) s) = s := by
  induction g generalizing s with
  | nil => rfl
  | cons f g ih =>
    simp only [List.foldl_cons, List.reverse_cons, List.foldl_append, List.foldl_nil]
    rw [ih (fun f hf => h f (List.mem_cons_of_mem _ hf))]
    exact h f (List.mem_cons_self) s

/-- Cancel the common dirty prefix in the two passes of the valuation scan. -/
theorem borrowed_prefix (h₂ : ∀ x : K, x+x=0) (d a b f : K) :
    (d+(a+b)*f)+(d+b*f) = a*f := by
  calc
    _ = (d+d)+((b*f+b*f)+a*f) := by ring
    _ = _ := by rw [h₂ d, h₂ (b*f), zero_add, zero_add]

theorem padding_valuation (p : K[X]) (s : ℕ) (h₀ : p.coeff 0 ≠ 0) :
    X^s ∣ X^s*p ∧ ¬ (X^(s+1) ∣ X^s*p) := by
  refine ⟨⟨p, rfl⟩, ?_⟩
  intro h
  have hz := (X_pow_dvd_iff.mp h) s (Nat.lt_succ_self s)
  have he := coeff_X_pow_mul p s 0
  rw [Nat.add_zero] at he
  exact h₀ (he.symm.trans hz)

def splitProducts (length : ℕ) : ℕ → ℕ
  | 0 => 0
  | fuel + 1 =>
    if length ≤ 1 then 0 else
      splitProducts (length / 2) fuel + splitProducts (length - length / 2) fuel + (length-1)

theorem numerator_paid : splitProducts 35 6 = 147 ∧ splitProducts 35 6 * 42 = 6174 := by decide

end GVQCC.LoewnerPhysical

#print axioms GVQCC.LoewnerPhysical.geo_boundary
#print axioms GVQCC.LoewnerPhysical.chart_value
#print axioms GVQCC.LoewnerPhysical.loewner_entry
#print axioms GVQCC.LoewnerPhysical.loewner_congruence
#print axioms GVQCC.LoewnerPhysical.evalRev_det_ne_zero
#print axioms GVQCC.LoewnerPhysical.loewner_rank_eq_hankel
#print axioms GVQCC.LoewnerPhysical.protected_chart
#print axioms GVQCC.LoewnerPhysical.padded_root
#print axioms GVQCC.LoewnerPhysical.moment_recurrence
#print axioms GVQCC.LoewnerPhysical.recurrence_unique
#print axioms GVQCC.LoewnerPhysical.padded_high_coefficient
#print axioms GVQCC.LoewnerPhysical.fold_monic
#print axioms GVQCC.LoewnerPhysical.row_carrier
#print axioms GVQCC.LoewnerPhysical.consumed_right
#print axioms GVQCC.LoewnerPhysical.right_denominator
#print axioms GVQCC.LoewnerPhysical.vanishing_det
#print axioms GVQCC.LoewnerPhysical.first_leaf_det
#print axioms GVQCC.LoewnerPhysical.unshear_shear
#print axioms GVQCC.LoewnerPhysical.shear_unshear
#print axioms GVQCC.LoewnerPhysical.stream_reverse
#print axioms GVQCC.LoewnerPhysical.borrowed_prefix
#print axioms GVQCC.LoewnerPhysical.padding_valuation
#print axioms GVQCC.LoewnerPhysical.numerator_paid
