import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Data.Finset.Powerset
import Mathlib.Tactic.Linarith

/-! # A Gram witness bounds the mass of a qutrit branch -/

namespace NCV.GramXV
open Matrix Finset
open scoped ComplexOrder Matrix

/-- Test the positive residual against one row of the witness. -/
private theorem test_row (v : Fin 9 → Fin 3 → ℂ) (w : Fin 9 → ℝ)
    (hA : (1 - ∑ i, w i • vecMulVec (v i) (star (v i))).PosSemidef)
    (x : Fin 3 → ℂ) :
    ∑ i, w i * Complex.normSq (∑ j, star (x j) * v i j) ≤ ∑ j, Complex.normSq (x j) := by
  let E : Matrix (Fin 3) (Fin 3) ℂ →+ ℂ :=
    { toFun := fun A => star x ⬝ᵥ A *ᵥ x
      map_zero' := by simp
      map_add' := fun A B => by rw [add_mulVec, dotProduct_add] }
  have unit : (E 1).re = ∑ j, Complex.normSq (x j) := by
    change (star x ⬝ᵥ (1 : Matrix (Fin 3) (Fin 3) ℂ) *ᵥ x).re = _
    rw [one_mulVec, dotProduct_comm]
    simp only [dotProduct, Complex.re_sum, Pi.star_apply, Complex.star_def,
      Complex.mul_conj, Complex.ofReal_re]
  have atom (r : ℝ) (u : Fin 3 → ℂ) :
      (E (r • vecMulVec u (star u))).re = r * Complex.normSq (star x ⬝ᵥ u) := by
    have act : (vecMulVec u (star u)) *ᵥ x = (star u ⬝ᵥ x) • u := by
      funext j
      simp only [mulVec, vecMulVec_apply, dotProduct, Pi.smul_apply, smul_eq_mul,
        mul_assoc, ← Finset.mul_sum]
      rw [mul_comm]
    change (star x ⬝ᵥ (r • vecMulVec u (star u)) *ᵥ x).re = _
    rw [smul_mulVec_assoc, act, dotProduct_smul, dotProduct_smul, Complex.smul_re,
      smul_eq_mul, smul_eq_mul, star_dotProduct u x, mul_comm (star _), Complex.star_def,
      Complex.mul_conj, Complex.ofReal_re]
  have h : 0 ≤ (E (1 - ∑ i, w i • vecMulVec (v i) (star (v i)))).re :=
    hA.re_dotProduct_nonneg x
  simpa only [map_sub, map_sum, Complex.sub_re, sub_nonneg, Complex.re_sum, unit, atom,
    dotProduct, Pi.star_apply] using h

/-- A witness whose squared overlaps are large on the support certifies the mass bound. -/
theorem bound (v : Fin 9 → Fin 3 → ℂ) (w : Fin 9 → ℝ) (hw : ∀ i, 0 ≤ w i)
    (hA : (1 - ∑ i, w i • vecMulVec (v i) (star (v i))).PosSemidef)
    (c : Fin 3 → Fin 3 → ℂ) (hc : 0 < ∑ b, ∑ j, Complex.normSq (c b j))
    (hd : ∀ i, w i ≠ 0 → 308 * (∑ b, ∑ j, Complex.normSq (c b j)) ≤
      9 * (∑ b, Complex.normSq (∑ j, star (c b j) * v i j))) : 77 * ∑ i, w i ≤ 9 / 4 := by
  let T := ∑ b, ∑ j, Complex.normSq (c b j)
  let f (i : Fin 9) (b : Fin 3) := Complex.normSq (∑ j, star (c b j) * v i j)
  have upper : (∑ i, w i * ∑ b, f i b) ≤ T := by
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_le_sum fun b _ => test_row v w hA (c b)
  have lower : (∑ i, w i) * (308 * T) ≤ 9 * (∑ i, w i * ∑ b, f i b) := by
    rw [Finset.sum_mul, Finset.mul_sum _ _ (9 : ℝ)]
    apply Finset.sum_le_sum
    intro i _
    by_cases hi : w i = 0
    · simp [hi]
    · rw [mul_left_comm (9 : ℝ)]
      exact mul_le_mul_of_nonneg_left (hd i hi) (hw i)
  apply le_of_mul_le_mul_right _ (show 0 < T from hc)
  linarith only [lower, upper]

/-- Extend a support of size at most five to one of the certified quintuples. -/
theorem cover (P : (Fin 3 → Fin 3 → ℂ) → Prop)
    (B : (Fin 3 → Fin 3 → ℂ) → Fin 9 → Prop) (w : Fin 9 → ℝ)
    (hw : (Finset.univ.filter fun i => w i ≠ 0).card ≤ 5)
    (h : ∀ s ∈ (Finset.univ : Finset (Fin 9)).powersetCard 5,
      ∃ c, P c ∧ ∀ i ∈ s, B c i) : ∃ c, P c ∧ ∀ i, w i ≠ 0 → B c i := by
  obtain ⟨s, hs, hu, hcard⟩ := Finset.exists_subsuperset_card_eq
    (Finset.subset_univ _) hw (by simp)
  obtain ⟨c, hc, hb⟩ := h s (Finset.mem_powersetCard.mpr ⟨hu, hcard⟩)
  exact ⟨c, hc, fun i hi => hb i (hs (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hi⟩))⟩

end NCV.GramXV
