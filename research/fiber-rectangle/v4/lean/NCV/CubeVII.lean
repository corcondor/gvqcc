import NCV.OrbitVII

/-! Higher alternating differences in arbitrary, possibly overlapping masks.
`survivors` records exactly the frequencies odd on *every* direction. -/
noncomputable section
namespace NCV.CubeVII
open NCV.Dimension NCV.OrbitVII Finset
variable {E : Type*}

def weighted (F : Finset (Finset E)) (w : Finset E → ℝ) (x : E → Bool) : ℝ :=
  ∑ C ∈ F, w C * (1 - character C x) / 2

def diff (f : (E → Bool) → ℝ) : List (E → Bool) → (E → Bool) → ℝ
  | [], x => f x
  | A :: L, x => diff f L (shift x A) - diff f L x

def survivors (F : Finset (Finset E)) : List (E → Bool) → Finset (Finset E)
  | [] => F
  | A :: L => (survivors F L).filter (fun C => character C A = -1)

lemma mem_survivors (F : Finset (Finset E)) (L : List (E → Bool)) (C : Finset E) :
    C ∈ survivors F L ↔ C ∈ F ∧ ∀ A ∈ L, character C A = -1 := by
  induction L with
  | nil => simp [survivors]
  | cons A L ih => simp [survivors, ih, and_assoc, and_left_comm, and_comm]

/-- A nonempty list, written as a prefix and a last mask. -/
theorem cube (F : Finset (Finset E)) (w : Finset E → ℝ) (x A : E → Bool) (L : List (E → Bool)) :
    diff (weighted F w) (L ++ [A]) x =
    (-2 : ℝ)^L.length * ∑ C ∈ survivors F (L ++ [A]), w C * character C x := by
  induction L generalizing x with
  | nil =>
    simp only [List.nil_append, diff, weighted, survivors, sum_filter, ← sum_sub_distrib,
      List.length_nil, pow_zero, one_mul]
    refine sum_congr rfl fun C _ => ?_
    rw [character_shift]
    rcases mul_self_eq_one_iff.mp (character_mul_self C A) with h|h <;> rw [h] <;> norm_num
    ring
  | cons B L ih =>
    rw [List.cons_append, diff, ih, ih, ← mul_sub, ← sum_sub_distrib, survivors, sum_filter,
      List.length_cons, pow_succ, mul_assoc]
    congr 1
    rw [mul_sum]
    refine sum_congr rfl fun C _ => ?_
    rw [character_shift]
    rcases mul_self_eq_one_iff.mp (character_mul_self C B) with h|h <;> rw [h] <;> norm_num
    ring

variable [DecidableEq E] [Fintype E]
private lemma energy (F : Finset (Finset E)) (w : Finset E → ℝ) :
    (∑ x, (∑ C ∈ F, w C * character C x)^2) =
    (Fintype.card (E → Bool) : ℝ) * ∑ C ∈ F, (w C)^2 := by
  have h (C D : Finset E) (x : E → Bool) :
      w C * character C x * (w D * character D x) = w C * w D * (character C x * character D x) := by ring
  simp only [sq, sum_mul_sum, h]
  rw [sum_comm, mul_sum]
  refine sum_congr rfl fun C hc => ?_
  rw [sum_comm]
  simp only [← mul_sum, sum_character_mul, mul_ite, mul_zero, sum_ite_eq, if_pos hc]
  ring

/-- Counting-measure Parseval formula. Divide by the cube size for the mean. -/
theorem cube_energy (F : Finset (Finset E)) (w : Finset E → ℝ) (A : E → Bool) (L : List (E → Bool)) :
    (∑ x, (diff (weighted F w) (L ++ [A]) x)^2) =
    (4 : ℝ)^L.length * ((Fintype.card (E → Bool) : ℝ) *
      ∑ C ∈ survivors F (L ++ [A]), (w C)^2) := by
  simp only [cube, mul_pow, ← mul_sum, energy]
  rw [← pow_mul, Nat.mul_comm, pow_mul]
  norm_num
end NCV.CubeVII
