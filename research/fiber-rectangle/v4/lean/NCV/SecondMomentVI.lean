import Mathlib.Algebra.Order.BigOperators.Expect
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

/-!
# Finite first and second moment bounds for a union of events

Events are indexed, so two different indices may represent the same event.
The second moment counts ordered pairs. The bounds need no independence
assumption, and remain valid for an empty family or a zero second moment.
-/

namespace NCV.SecondMomentVI
open Finset
open scoped BigOperators

variable {Ω ι : Type*} [Fintype Ω] [Fintype ι]

/-- Uniform probability on a nonempty finite space; zero for the empty space. -/
noncomputable def mass (A : Finset Ω) : ℝ := (A.card : ℝ) / Fintype.card Ω

variable [DecidableEq Ω]

private noncomputable def hit (A : Finset Ω) (x : Ω) : ℝ := if x ∈ A then 1 else 0

private lemma expect_hit (A : Finset Ω) : (𝔼 x, hit A x) = mass A := by
  simp only [Fintype.expect_eq_sum_div_card, hit, sum_boole, filter_mem_eq_inter,
    univ_inter, mass]

omit [Fintype Ω] in
private lemma hit_mul (A B : Finset Ω) (x : Ω) : hit A x * hit B x = hit (A ∩ B) x := by
  by_cases h : x ∈ A <;> simp [hit, h]

/-- Cauchy–Schwarz on the number of hits, with the two moments written
as sums of event probabilities and pairwise intersection probabilities. -/
theorem second_moment (A : ι → Finset Ω) :
    (∑ i, mass (A i)) ^ 2 ≤ mass (univ.biUnion A) * ∑ i, ∑ j, mass (A i ∩ A j) := by
  let U := univ.biUnion A
  let X := fun x => ∑ i, hit (A i) x
  have restrict (x : Ω) : hit U x * X x = X x := by
    by_cases h : x ∈ U
    · simp [hit, h]
    · have hx (i : ι) : x ∉ A i := fun hi => h (mem_biUnion.mpr ⟨i, mem_univ _, hi⟩)
      simp [X, hit, hx]
  have first : (𝔼 x, X x) = ∑ i, mass (A i) := by
    simp only [X, expect_sum_comm, expect_hit]
  have second : (𝔼 x, X x ^ 2) = ∑ i, ∑ j, mass (A i ∩ A j) := by
    simp only [X, sq, sum_mul_sum, hit_mul, expect_sum_comm, expect_hit]
  have hu (x : Ω) : hit U x ^ 2 = hit U x := by rw [sq, hit_mul, inter_self]
  have cs := expect_mul_sq_le_sq_mul_sq univ (hit U) X
  simpa only [restrict, first, hu, expect_hit, second] using cs

/-- A lower bound for the probability of at least one hit. The factor
`M * (M - 1)` counts ordered distinct pairs for `M = Fintype.card ι`.
No division by a possibly zero upper bound is required. -/
theorem union_lower (A : ι → Finset Ω) {pLower pUpper pPair : ℝ}
    (h0 : 0 ≤ pLower) (hl : ∀ i, pLower ≤ mass (A i))
    (hu : ∀ i, mass (A i) ≤ pUpper)
    (hp : ∀ i j, i ≠ j → mass (A i ∩ A j) ≤ pPair) :
    ((Fintype.card ι : ℝ) * pLower) ^ 2 ≤ mass (univ.biUnion A) *
      (Fintype.card ι * pUpper + Fintype.card ι * ((Fintype.card ι : ℝ) - 1) * pPair) := by
  classical
  have first : (Fintype.card ι : ℝ) * pLower ≤ ∑ i, mass (A i) := by
    simpa only [sum_const, card_univ, nsmul_eq_mul] using
      sum_le_sum (s := univ) (fun i _ => hl i)
  have row (i : ι) : (∑ j, mass (A i ∩ A j)) ≤
      pUpper + ((Fintype.card ι : ℝ) - 1) * pPair := by
    calc
      _ ≤ ∑ j, (pPair + if i = j then pUpper - pPair else 0) := by
        apply sum_le_sum
        intro j _
        by_cases hij : i = j
        · subst j
          simpa using hu i
        · simpa [hij] using hp i j hij
      _ = _ := by simp [sum_add_distrib]; ring
  calc
    _ ≤ (∑ i, mass (A i)) ^ 2 := pow_le_pow_left₀ (by positivity) first 2
    _ ≤ _ := second_moment A
    _ ≤ _ := by
      apply mul_le_mul_of_nonneg_left _ (by unfold mass; positivity)
      refine (sum_le_sum (s := univ) (fun i _ => row i)).trans_eq ?_
      rw [sum_const, card_univ, nsmul_eq_mul]
      ring

/-- First moment (union) upper bound under a common event bound. -/
theorem union_upper (A : ι → Finset Ω) {pUpper : ℝ} (hu : ∀ i, mass (A i) ≤ pUpper) :
    mass (univ.biUnion A) ≤ Fintype.card ι * pUpper := by
  calc
    _ ≤ ∑ i, mass (A i) := by
      simp only [mass, div_eq_mul_inv, ← sum_mul]
      apply mul_le_mul_of_nonneg_right _ (by positivity)
      exact_mod_cast (card_biUnion_le (s := univ) (t := A))
    _ ≤ _ := by
      simpa only [sum_const, card_univ, nsmul_eq_mul] using
        sum_le_sum (s := univ) (fun i _ => hu i)

end NCV.SecondMomentVI
