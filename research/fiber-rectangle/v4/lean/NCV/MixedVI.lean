import NCV.Dimension

/-! Discrete derivatives of a negative-count coordinate. The four observations
form a rectangle in the space of signings; the surviving terms are exactly
those cycles that contain both specified edges. -/
noncomputable section
namespace NCV.MixedVI
open NCV.Dimension Finset
variable {E : Type*} [DecidableEq E]

def flip (e : E) (x : E → Bool) : E → Bool := fun i => if e = i then !(x i) else x i

theorem flip_character (C : Finset E) (x : E → Bool) (e : E) :
    character C (flip e x) = (if e ∈ C then -1 else 1) * character C x := by
  have h (i : E) : (if flip e x i then (-1 : ℝ) else 1) =
      (if e = i then -1 else 1) * (if x i then -1 else 1) := by
    by_cases he : e = i
    · subst i; cases hi : x e <;> simp [flip,hi]
    · simp [flip,he]
  simp only [character,h,prod_mul_distrib,prod_ite_eq]

omit [DecidableEq E] in
lemma double_negative (C : Finset E) (x : E → Bool) :
    (2 : ℝ) * (if character C x = -1 then 1 else 0) = 1 - character C x := by
  rcases mul_self_eq_one_iff.mp (character_mul_self C x) with h|h <;> norm_num [h]

theorem derivative (F : Finset (Finset E)) (j : ↥(lengths F)) (x : E → Bool) (e : E) :
    negativeVector F (flip e x) j - negativeVector F x j =
      ∑ C ∈ (F.filter fun D => D.card = j.val).filter (fun D => e ∈ D), character C x := by
  rw [negativeVector, negativeVector, natCast_card_filter, natCast_card_filter,
      sum_filter (fun D => e ∈ D), ← sum_sub_distrib]
  refine sum_congr rfl fun C _ => ?_
  apply mul_left_cancel₀ (show (2 : ℝ) ≠ 0 by norm_num)
  rw [mul_sub, double_negative, double_negative, flip_character]
  split <;> ring

theorem mixed (F : Finset (Finset E)) (j : ↥(lengths F)) (x : E → Bool) (e f : E) :
    negativeVector F (flip e (flip f x)) j - negativeVector F (flip f x) j -
      (negativeVector F (flip e x) j - negativeVector F x j) =
    -2 * ∑ C ∈ (F.filter fun D => D.card = j.val).filter (fun D => e ∈ D ∧ f ∈ D),
      character C x := by
  rw [derivative, derivative, ← sum_sub_distrib, ← filter_filter, sum_filter (fun D => f ∈ D), mul_sum]
  refine sum_congr rfl fun C _ => ?_
  rw [flip_character]
  split <;> ring

theorem singleton_mixed (F : Finset (Finset E)) (j : ↥(lengths F)) (x : E → Bool)
    (e f : E) (C : Finset E)
    (h : (F.filter fun D => D.card = j.val).filter (fun D => e ∈ D ∧ f ∈ D) = {C}) :
    |negativeVector F (flip e (flip f x)) j - negativeVector F (flip f x) j -
      (negativeVector F (flip e x) j - negativeVector F x j)| = 2 := by
  rw [mixed, h, sum_singleton]
  rcases mul_self_eq_one_iff.mp (character_mul_self C x) with he|he <;> norm_num [he]

end NCV.MixedVI
