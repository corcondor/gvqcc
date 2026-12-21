import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# A signed facet certificate survives a probability correction

`B` indexes branches and `I` indexes real perturbation coordinates. The analytic
input is a uniform lower estimate for each score. The remaining argument uses
only finite sums and real inequalities, with no matrix or regularity assumptions.
-/

namespace NCV.ConeXVI
open Finset

variable {B I : Type*} [Fintype B] [Fintype I]

private theorem pairing_bound {A : Type*} (S : Finset A) (a x : A → ℝ) {r : ℝ}
    (hx : ∀ i, |x i| ≤ r) : |∑ i ∈ S, a i * x i| ≤ (∑ i ∈ S, |a i|) * r := by
  rw [Finset.sum_mul]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i _ => ?_)
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (hx i) (abs_nonneg _)

/-- The entrywise budget keeps the corrected distribution in the open simplex. -/
theorem corrected_probability (π e : B → ℝ) {t : ℝ} (ht : t ≤ 1 / 2000000)
    (hπ : ∀ b, 0.001009 ≤ π b) (hsum : ∑ b, π b = 1)
    (he : ∀ b, |e b| ≤ 95*t + 0.000000001) (he0 : ∑ b, e b = 0) :
    (∀ b, 0 < π b + e b) ∧ (∑ b, (π b + e b)) = 1 := by
  constructor
  · intro b
    linarith only [ht, hπ b, neg_le_of_abs_le (he b)]
  · rw [sum_add_distrib, hsum, he0, add_zero]

variable [DecidableEq I]

/-- At the selected coordinate the signed gain is exact; all remaining
coordinates may contribute with the worst possible sign. -/
theorem facet_gain (G δ : I → ℝ) (j : I) (σ t : ℝ)
    (hδ : ∀ i, |δ i| ≤ t) (hj : δ j = σ*t)
    (hfacet : 0.00624 ≤ σ * G j - ∑ i ∈ univ.erase j, |G i|) :
    0.00624*t ≤ ∑ i, G i * δ i := by
  have ht := (abs_nonneg _).trans (hδ j)
  have hrest := neg_le_of_abs_le (pairing_bound (univ.erase j) G δ hδ)
  rw [← sum_erase_add univ (fun i => G i * δ i) (mem_univ j), hj]
  linarith only [hrest, mul_le_mul_of_nonneg_right hfacet ht]

/-- Scalar endgame for one active facet. For 28 coordinates there are 56
choices of coordinate and sign; only a certificate for the active one enters.
The gradient `G` is averaged with the *uncorrected* weights. -/
theorem corrected_gain (π e s : B → ℝ) (g : B → I → ℝ) (δ : I → ℝ)
    (j : I) (σ t p : ℝ) (ht : t ≤ 1 / 2000000)
    (hδ : ∀ i, |δ i| ≤ t) (hj : δ j = σ*t)
    (hπ : ∀ b, 0.001009 ≤ π b) (hsum : ∑ b, π b = 1)
    (he : ∀ b, |e b| ≤ 95*t + 0.000000001) (he0 : ∑ b, e b = 0)
    (he₁ : ∑ b, |e b| ≤ 9 * (95*t + 0.000000001))
    (hg : ∀ b, ∑ i, |g b i| ≤ 0.8)
    (hs : ∀ b, p + (∑ i, g b i * δ i) - 920*t^2 - 0.000000002*t ≤ s b)
    (hfacet : let G := fun i => ∑ b, π b * g b i
              0.00624 ≤ σ * G j - ∑ i ∈ univ.erase j, |G i|) :
    (∀ b, 0 < π b + e b) ∧ (∑ b, (π b + e b)) = 1 ∧
    p + 0.0054*t ≤ (∑ b, (π b + e b) * s b) ∧
    (0 < t → p < ∑ b, (π b + e b) * s b) := by
  obtain ⟨hpos, htotal⟩ := corrected_probability π e ht hπ hsum he he0
  have ht0 := (abs_nonneg _).trans (hδ j)
  let d := fun b => ∑ i, g b i * δ i
  let G := fun i => ∑ b, π b * g b i
  have base : 0.00624*t ≤ ∑ b, π b * d b := by
    have swap : (∑ b, π b * d b) = ∑ i, G i * δ i := by
      simp only [d, G, Finset.mul_sum, Finset.sum_mul, mul_assoc]
      exact sum_comm
    rw [swap]
    exact facet_gain G δ j σ t hδ hj hfacet
  have hd (b : B) : |d b| ≤ 0.8*t :=
    (pairing_bound univ (g b) δ hδ).trans (mul_le_mul_of_nonneg_right (hg b) ht0)
  have cost := neg_le_of_abs_le ((pairing_bound univ e d hd).trans
    (mul_le_mul_of_nonneg_right he₁ (mul_nonneg (by norm_num) ht0)))
  have gain : p + 0.0054*t ≤ ∑ b, (π b + e b) * s b := by
    calc
      _ ≤ (p - 920*t^2 - 0.000000002*t) + (∑ b, π b * d b) + ∑ b, e b * d b := by
        linarith only [base, cost, ht0, mul_le_mul_of_nonneg_right ht ht0]
      _ = ∑ b, ((π b + e b) * (p - 920*t^2 - 0.000000002*t) + π b * d b + e b * d b) := by
        rw [sum_add_distrib, sum_add_distrib, ← Finset.sum_mul, htotal, one_mul]
      _ ≤ _ := by
        refine sum_le_sum fun b _ => ?_
        have h := mul_le_mul_of_nonneg_left (hs b) (hpos b).le
        dsimp only [d]
        linarith only [h]
  refine ⟨hpos, htotal, gain, fun h => ?_⟩
  linarith only [h, gain]

end NCV.ConeXVI
