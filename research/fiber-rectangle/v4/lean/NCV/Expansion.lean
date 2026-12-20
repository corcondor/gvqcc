import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Finset.SymmDiff
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
The subset transform and the switching obstruction, for arbitrary finite
families of sets of edges. This file does not assume the path-block formula.
-/
namespace NCV.Expansion
open Finset
open scoped symmDiff
variable {E : Type*} [DecidableEq E]

/-- Sign on the edges in C when exactly H is negative. -/
def sign (H C : Finset E) : ℝ := ∏ e ∈ C, if e ∈ H then (-1 : ℝ) else 1

lemma sign_flip_product (H C : Finset E) :
    sign H C = ∏ e ∈ H, (1 + if e ∈ C then (-2 : ℝ) else 0) := by
  have h (e : E) : (1 + if e ∈ C then (-2 : ℝ) else 0) =
      (if e ∈ C then (-1 : ℝ) else 1) := by split <;> norm_num
  have t (A B : Finset E) : (∏ e ∈ A, if e ∈ B then (-1 : ℝ) else 1) =
      (-1 : ℝ) ^ (A ∩ B).card := by
    rw [Finset.prod_ite, Finset.prod_const, Finset.prod_const_one, mul_one]
    congr 2
  simp only [sign, h, t, inter_comm C H]

lemma sign_sq (H C : Finset E) : sign H C * sign H C = 1 := by
  unfold sign
  rw [← prod_mul_distrib]
  apply prod_eq_one
  intro e _
  split <;> norm_num

/-- The empty subset contributes one. -/
lemma sign_transform (H C : Finset E) :
    sign H C = ∑ F ∈ H.powerset, if F ⊆ C then (-2 : ℝ) ^ F.card else 0 := by
  rw [sign_flip_product, prod_one_add]
  apply sum_congr rfl
  intro F _
  rw [prod_ite_zero, prod_const]
  by_cases h : F ⊆ C
  · rw [if_pos (show ∀ e ∈ F, e ∈ C from fun _ he => h he), if_pos h]
  · have h' : ¬ ∀ e ∈ F, e ∈ C := fun hh => h (fun {x} hx => hh x hx)
    simp [h, h']

noncomputable section
/-- The number of members of `cycles` containing `F`, not a count of embeddings. -/
def extensions (cycles : Finset (Finset E)) (F : Finset E) : ℕ :=
  (cycles.filter fun C => F ⊆ C).card

/-- General negative-count expansion. No graph-specific hypotheses are needed. -/
theorem negative_count (cycles : Finset (Finset E)) (H : Finset E) :
    ((cycles.filter fun C => sign H C = -1).card : ℝ) =
      ∑ F ∈ H.powerset.erase ∅, (-2 : ℝ) ^ (F.card - 1) * extensions cycles F := by
  have point (C : Finset E) : (if sign H C = -1 then (1 : ℝ) else 0) =
      ∑ F ∈ H.powerset.erase ∅, if F ⊆ C then (-2 : ℝ) ^ (F.card - 1) else 0 := by
    have h : (-2 : ℝ) * (∑ F ∈ H.powerset.erase ∅, if F ⊆ C then (-2 : ℝ) ^ (F.card - 1) else 0) =
        sign H C - 1 := by
      rw [sign_transform, mul_sum, ← show (if (∅ : Finset E) ⊆ C then (-2 : ℝ) ^ (∅ : Finset E).card else 0) = 1 by simp]
      rw [← Finset.sum_erase_eq_sub (s := H.powerset) (f := fun F => if F ⊆ C then (-2 : ℝ) ^ F.card else 0) (by simp : (∅ : Finset E) ∈ H.powerset)]
      apply sum_congr rfl
      intro F hF
      have hp := card_pos.mpr (nonempty_iff_ne_empty.mpr (mem_erase.mp hF).1)
      by_cases hs : F ⊆ C
      · simp only [hs, if_true]
        rw [← pow_succ', Nat.sub_add_cancel hp]
      · simp [hs]
    apply mul_left_cancel₀ (show (-2 : ℝ) ≠ 0 by norm_num)
    rw [h]
    rcases mul_self_eq_one_iff.mp (sign_sq H C) with he | he <;> norm_num [he]
  rw [natCast_card_filter]
  simp_rw [point]
  rw [Finset.sum_comm]
  apply sum_congr rfl
  intro F _
  simp only [extensions, natCast_card_filter, mul_sum, mul_ite, mul_one, mul_zero]

end

/-- Switching a set D of signs increases the count whenever fewer than half
its members were negative. No degree or connectivity assumptions here. -/
theorem switch_increases (H D : Finset E) (h : 2 * (H ∩ D).card < D.card) :
    H.card < (H ∆ D).card := by
  have hd : Disjoint (H \ D) (D \ H) := by
    rw [disjoint_left]
    exact fun _ ha hb => (mem_sdiff.mp ha).2 (mem_sdiff.mp hb).1
  change H.card < ((H \ D) ∪ (D \ H)).card
  rw [card_union_of_disjoint hd]
  have h₁ := card_sdiff_add_card_inter H D
  have h₂ := card_sdiff_add_card_inter D H
  rw [inter_comm D H] at h₂
  omega

end NCV.Expansion
