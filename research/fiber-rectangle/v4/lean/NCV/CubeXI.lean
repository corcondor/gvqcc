import Mathlib.LinearAlgebra.Matrix.Symmetric
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic

/-!
# The cube and even prism test

The two vertices of a rung give a transfer matrix `M T` on pairs of colours.
Testing it on the indicator of the diagonal recovers the squared norm of `T`.
We bound every even power trace from below by the corresponding power of this
Rayleigh quotient, using only finite sums and Cauchy–Schwarz.
-/

noncomputable section
namespace NCV.CubeXI

open Finset Matrix

section Symmetric
variable {α : Type*} [Fintype α] {A : Matrix α α ℝ}

/-- For a symmetric matrix the trace of its square counts all entry squares. -/
theorem trace_mul_self (hA : A.IsSymm) :
    (A * A).trace = ∑ i, ∑ j, A i j ^ 2 := by
  simp only [trace, diag_apply, Matrix.mul_apply]
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  rw [hA.apply i j, sq]

private lemma trace_mul_self_pos (hA : A.IsSymm) (hne : A ≠ 0) :
    0 < (A * A).trace := by
  obtain ⟨i, hi⟩ := not_forall.mp (mt Matrix.ext_iff.mp hne)
  obtain ⟨j, hj⟩ := not_forall.mp hi
  rw [trace_mul_self hA]
  exact sum_pos' (fun _ _ => sum_nonneg fun _ _ => sq_nonneg _)
    ⟨i, mem_univ _, sum_pos' (fun _ _ => sq_nonneg _) ⟨j, mem_univ _, sq_pos_of_ne_zero hj⟩⟩

/-- A nonzero real symmetric matrix has positive trace at every positive even power. -/
theorem trace_even_pos [DecidableEq α] (hA : A.IsSymm) (hne : A ≠ 0) (k : ℕ) (hk : 0 < k) :
    0 < (A ^ (2 * k)).trace := by
  induction k with
  | zero => exact (Nat.lt_irrefl _ hk).elim
  | succ k ih =>
    rw [Nat.two_mul, pow_add]
    apply trace_mul_self_pos (hA.pow _)
    cases k with
    | zero => simpa using hne
    | succ j =>
      intro h
      have hz : A ^ (2 * (j + 1)) = 0 := pow_eq_zero_of_le (by omega) h
      exact (ih (Nat.succ_pos _)).ne' (by rw [hz, trace_zero])

private lemma dot_sq_le (u v : α → ℝ) : (u ⬝ᵥ v) ^ 2 ≤ (u ⬝ᵥ u) * (v ⬝ᵥ v) := by
  simpa only [dotProduct, sq] using sum_mul_sq_le_sq_mul_sq univ u v

private lemma dot_nonneg (v : α → ℝ) : 0 ≤ v ⬝ᵥ v :=
  sum_nonneg fun _ _ => mul_self_nonneg _

/-- A lower bound on squared norm growth persists under applying `A` again:
`‖Au‖⁴ ≤ ‖u‖² ‖A²u‖²` by symmetry. -/
private lemma growth_step (hA : A.IsSymm) (u : α → ℝ) (r : ℝ)
    (h : r ^ 2 * (u ⬝ᵥ u) ≤ (A *ᵥ u) ⬝ᵥ (A *ᵥ u)) :
    r ^ 2 * ((A *ᵥ u) ⬝ᵥ (A *ᵥ u)) ≤ (A *ᵥ A *ᵥ u) ⬝ᵥ (A *ᵥ A *ᵥ u) := by
  let v := A *ᵥ u
  change r ^ 2 * (v ⬝ᵥ v) ≤ (A *ᵥ v) ⬝ᵥ (A *ᵥ v)
  rcases (dot_nonneg v).eq_or_lt with hz | hp
  · rw [← hz, mul_zero]
    exact dot_nonneg _
  have hcs := dot_sq_le u (A *ᵥ v)
  rw [dotProduct_mulVec, ← mulVec_transpose, hA.eq] at hcs
  apply le_of_mul_le_mul_right _ hp
  calc
    _ = r ^ 2 * (v ⬝ᵥ v) ^ 2 := by rw [mul_assoc, sq (v ⬝ᵥ v)]
    _ ≤ r ^ 2 * ((u ⬝ᵥ u) * ((A *ᵥ v) ⬝ᵥ (A *ᵥ v))) :=
      mul_le_mul_of_nonneg_left hcs (sq_nonneg _)
    _ ≤ _ := by
      rw [← mul_assoc, mul_comm _ (v ⬝ᵥ v)]
      exact mul_le_mul_of_nonneg_right h (dot_nonneg _)

/-- The Rayleigh quotient raised to any even power is bounded above by the
trace at that power. No diagonalization or eigenvalue assumptions are needed. -/
theorem rayleigh_pow_le_trace [DecidableEq α] (hA : A.IsSymm) (v : α → ℝ)
    (hv : 0 < v ⬝ᵥ v) (k : ℕ) :
    ((v ⬝ᵥ (A *ᵥ v)) / (v ⬝ᵥ v)) ^ (2 * k) ≤ (A ^ (2 * k)).trace := by
  let r := (v ⬝ᵥ (A *ᵥ v)) / (v ⬝ᵥ v)
  let w := fun j : ℕ => A ^ j *ᵥ v
  have w0 : w 0 = v := by simp [w]
  have ws (j : ℕ) : w (j + 1) = A *ᵥ w j := by simp only [w, pow_succ', mulVec_mulVec]
  have step (j : ℕ) : r ^ 2 * (w j ⬝ᵥ w j) ≤ (A *ᵥ w j) ⬝ᵥ (A *ᵥ w j) := by
    induction j with
    | zero =>
      rw [w0]
      apply le_of_mul_le_mul_right _ hv
      rw [mul_assoc, ← sq, ← mul_pow, show r * (v ⬝ᵥ v) = _ from div_mul_cancel₀ _ hv.ne',
        mul_comm _ (v ⬝ᵥ v)]
      exact dot_sq_le _ _
    | succ j ih =>
      rw [ws]
      exact growth_step hA _ _ ih
  have lower (j : ℕ) : (r ^ 2) ^ j * (v ⬝ᵥ v) ≤ w j ⬝ᵥ w j := by
    induction j with
    | zero => simp [w0]
    | succ j ih =>
      rw [pow_succ', mul_assoc, ws]
      exact (mul_le_mul_of_nonneg_left ih (sq_nonneg _)).trans (step j)
  apply le_of_mul_le_mul_right _ hv
  rw [pow_mul, Nat.two_mul, pow_add, trace_mul_self (hA.pow _)]
  refine (lower k).trans ?_
  rw [sum_mul]
  exact sum_le_sum fun i _ => by simpa only [dotProduct, sq] using dot_sq_le ((A ^ k) i) v

end Symmetric

section Tensor
variable {ι : Type*} [Fintype ι] (T : ι → ι → ι → ℝ)

/-- Transfer across a rung, contracting the common edge of colour `x`. -/
def M : Matrix (ι × ι) (ι × ι) ℝ :=
  Matrix.of fun p q => ∑ x, T x p.1 q.1 * T x p.2 q.2

lemma M_apply (a b c d : ι) : M T (a, b) (c, d) = ∑ x, T x a c * T x b d := rfl

theorem M_isSymm (hs : ∀ x a c, T x a c = T x c a) : (M T).IsSymm := by
  apply Matrix.IsSymm.ext_iff.mpr
  rintro ⟨a, b⟩ ⟨c, d⟩
  rw [M_apply, M_apply]
  exact sum_congr rfl fun x _ => by rw [hs x c a, hs x d b]

/-- Restricting both pair indices to the diagonal detects the entire tensor,
without symmetry or sign assumptions. -/
theorem diag_sum : (∑ a, ∑ c, M T (a, a) (c, c)) = ∑ x, ∑ a, ∑ c, T x a c ^ 2 := by
  simp only [M_apply, sq]
  conv_rhs => rw [sum_comm]
  exact sum_congr rfl fun _ _ => sum_comm

theorem sum_sq_pos (hne : T ≠ 0) : 0 < ∑ x, ∑ a, ∑ c, T x a c ^ 2 := by
  obtain ⟨x, hx⟩ := Function.ne_iff.mp hne
  obtain ⟨a, ha⟩ := Function.ne_iff.mp hx
  obtain ⟨c, hc⟩ := Function.ne_iff.mp ha
  refine sum_pos' (fun _ _ => sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _)
    ⟨x, mem_univ _, ?_⟩
  refine sum_pos' (fun _ _ => sum_nonneg fun _ _ => sq_nonneg _) ⟨a, mem_univ _, ?_⟩
  exact sum_pos' (fun _ _ => sq_nonneg _) ⟨c, mem_univ _, sq_pos_of_ne_zero hc⟩

theorem M_ne_zero (hne : T ≠ 0) : M T ≠ 0 := by
  intro hz
  have h := sum_sq_pos T hne
  rw [← diag_sum, hz] at h
  simp at h

variable [DecidableEq ι]

/-- Strict positivity for every even prism with a positive number of rungs. -/
theorem prism_pos (hs : ∀ x a c, T x a c = T x c a) (hne : T ≠ 0) (k : ℕ) (hk : 0 < k) :
    0 < (M T ^ (2 * k)).trace :=
  trace_even_pos (M_isSymm T hs) (M_ne_zero T hne) k hk

/-- Four rungs give the cube. -/
theorem cube_pos (hs : ∀ x a c, T x a c = T x c a) (hne : T ≠ 0) :
    0 < (M T ^ 4).trace :=
  prism_pos T hs hne 2 (by decide)

variable [Nonempty ι]

/-- The diagonal test vector gives a quantitative bound for all even prisms. -/
theorem prism_lower_bound (hs : ∀ x a c, T x a c = T x c a) (k : ℕ) :
    ((∑ x, ∑ a, ∑ c, T x a c ^ 2) / (Fintype.card ι : ℝ)) ^ (2 * k) ≤
      (M T ^ (2 * k)).trace := by
  let v : ι × ι → ℝ := fun p => if p.1 = p.2 then 1 else 0
  have hv : v ⬝ᵥ v = (Fintype.card ι : ℝ) := by
    simp [dotProduct, Fintype.sum_prod_type, v, ite_mul]
  have hM : v ⬝ᵥ (M T *ᵥ v) = ∑ x, ∑ a, ∑ c, T x a c ^ 2 := by
    rw [← diag_sum]
    simp [dotProduct, mulVec, Fintype.sum_prod_type, v, ite_mul, mul_ite]
  have hp : 0 < v ⬝ᵥ v := hv.symm ▸ (Nat.cast_pos.mpr Fintype.card_pos)
  simpa only [hv, hM] using rayleigh_pow_le_trace (M_isSymm T hs) v hp k

theorem cube_lower_bound (hs : ∀ x a c, T x a c = T x c a) :
    ((∑ x, ∑ a, ∑ c, T x a c ^ 2) / (Fintype.card ι : ℝ)) ^ 4 ≤ (M T ^ 4).trace :=
  prism_lower_bound T hs 2

end Tensor
end NCV.CubeXI
