import Mathlib.Analysis.Complex.Basic
import Mathlib.Algebra.Order.BigOperators.Expect
import Mathlib.Tactic.Ring

/-!
A single cut of the core.  The sum form avoids dividing by a possibly empty
finite set.  U,V index arbitrary configurations of the two star families.
The factors depending on just one side can be arbitrary phases.
-/
namespace NCV.CutVII
open Finset Complex
open scoped ComplexConjugate
variable {U V : Type*} [Fintype U] [Fintype V]

private lemma gram_identity (g : V → ℂ) (b : U → V → ℂ) :
    (↑(∑ u, ‖∑ v, g v * b u v‖ ^ 2) : ℂ) =
      ∑ v, ∑ w, (g v * conj (g w)) * ∑ u, b u v * conj (b u w) := by
  rw [ofReal_sum]
  simp only [Complex.sq_norm, ← Complex.mul_conj, map_sum, map_mul, sum_mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun v _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun w _ => ?_
  rw [mul_sum]
  refine sum_congr rfl fun u _ => ?_
  ring

/-- One Cauchy–Schwarz step isolates the cross term, independent of the number
of variables or the length of the paths used to define `b`. -/
theorem one_cut (f : U → ℂ) (g : V → ℂ) (b : U → V → ℂ)
    (hf : ∀ u, ‖f u‖ = 1) (hg : ∀ v, ‖g v‖ = 1) :
    ‖∑ u, ∑ v, f u * g v * b u v‖ ^ 2 ≤
      (Fintype.card U : ℝ) * ∑ v, ∑ w, ‖∑ u, b u v * conj (b u w)‖ := by
  let h (u : U) := ∑ v, g v * b u v
  have hsum : (∑ u, ∑ v, f u * g v * b u v) = ∑ u, f u * h u := by
    simp only [h, mul_sum, mul_assoc]
  rw [hsum]
  have hn : ‖∑ u, f u * h u‖ ≤ ∑ u, ‖h u‖ := by
    simpa only [norm_mul,hf,one_mul] using norm_sum_le univ (fun u => f u * h u)
  calc
    _ ≤ (∑ u, ‖h u‖) ^ 2 := (sq_le_sq₀ (norm_nonneg _) (sum_nonneg fun _ _ => norm_nonneg _)).mpr hn
    _ ≤ (Fintype.card U : ℝ) * ∑ u, ‖h u‖^2 := by
      simpa using sum_mul_sq_le_sq_mul_sq univ (fun _ : U => (1 : ℝ)) (fun u => ‖h u‖)
    _ ≤ _ := by
      apply mul_le_mul_of_nonneg_left _ (Nat.cast_nonneg _)
      have hpos : 0 ≤ ∑ u, ‖h u‖^2 := sum_nonneg fun _ _ => sq_nonneg _
      conv_lhs => rw [← abs_of_nonneg hpos, ← Real.norm_eq_abs, ← norm_real, gram_identity g b]
      refine (norm_sum_le _ _).trans ?_
      apply sum_le_sum
      intro v _
      refine (norm_sum_le _ _).trans ?_
      apply sum_le_sum
      intro w _
      simp only [norm_mul, norm_conj, hg, one_mul, le_refl]
end NCV.CutVII
