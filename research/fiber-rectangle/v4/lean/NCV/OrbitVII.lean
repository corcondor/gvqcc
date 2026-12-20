import NCV.Dimension

/-!
# Orbit kernels and covariance of negative-count responses

The kernels are unnormalised. Their composition under uniform averaging over
signings corresponds to intersection of families. For actual counts, taking
differences of two translates cancels the constant term, so no restriction on
the presence of the empty edge set in either family is needed.
-/

noncomputable section
namespace NCV.OrbitVII
open NCV.Dimension Finset

variable {E : Type*}

/-- Pointwise XOR of two signings. -/
def shift (X A : E → Bool) : E → Bool := fun e => X e ^^ A e

lemma character_shift (C : Finset E) (X A : E → Bool) :
    character C (shift X A) = character C X * character C A := by
  unfold character
  rw [← prod_mul_distrib]
  refine prod_congr rfl fun e _ => ?_
  unfold shift
  cases X e <;> cases A e <;> norm_num

/-- The unnormalised kernel of a family of distinct edge sets. -/
def kernel (F : Finset (Finset E)) (A B : E → Bool) : ℝ :=
  ∑ C ∈ F, character C A * character C B

lemma kernel_symm (F : Finset (Finset E)) (A B : E → Bool) :
    kernel F A B = kernel F B A := by
  exact sum_congr rfl fun _ _ => mul_comm _ _

/-- The number of negatively signed members of `F`, cast to the reals. -/
def neg (F : Finset (Finset E)) (X : E → Bool) : ℝ :=
  ((F.filter fun C => character C X = -1).card : ℝ)

theorem neg_shift (F : Finset (Finset E)) (X A : E → Bool) :
    neg F (shift X A) = ((F.card : ℝ) - kernel F X A) / 2 := by
  rw [eq_div_iff (by norm_num : (2 : ℝ) ≠ 0), neg, natCast_card_filter, sum_mul, kernel]
  have h : (F.card : ℝ) = ∑ _C ∈ F, (1 : ℝ) := by simp
  rw [h, ← sum_sub_distrib]
  refine sum_congr rfl fun C _ => ?_
  rw [← character_shift]
  rcases mul_self_eq_one_iff.mp (character_mul_self C (shift X A)) with he | he <;>
    norm_num [he]

lemma response (F : Finset (Finset E)) (X A B : E → Bool) :
    neg F (shift X A) - neg F (shift X B) = (kernel F X B - kernel F X A) / 2 := by
  rw [neg_shift, neg_shift]
  ring

variable [DecidableEq E] [Fintype E]

/-- A response has mean zero: each translation permutes the cube. -/
theorem sum_response (F : Finset (Finset E)) (A B : E → Bool) :
    (∑ X, (neg F (shift X A) - neg F (shift X B))) = 0 := by
  have perm (D : E → Bool) : Function.Involutive (fun X => shift X D) := by
    intro X
    funext e
    simp [shift]
  rw [sum_sub_distrib, (perm A).bijective.sum_comp (neg F),
    (perm B).bijective.sum_comp (neg F), sub_self]

/-- Averaging against a character keeps exactly those frequencies in the family. -/
theorem kernel_extract (G : Finset (Finset E)) (C : Finset E) (B : E → Bool) :
    (∑ X, character C X * kernel G X B) =
      if C ∈ G then (Fintype.card (E → Bool) : ℝ) * character C B else 0 := by
  simp only [kernel, mul_sum, ← mul_assoc]
  rw [sum_comm]
  simp only [← sum_mul, sum_character_mul, ite_mul, zero_mul, sum_ite_eq]

/-- Unnormalised convolution on the cube gives the intersection kernel. -/
theorem kernel_convolution (F G : Finset (Finset E)) (A B : E → Bool) :
    (∑ X, kernel F A X * kernel G X B) =
      (Fintype.card (E → Bool) : ℝ) * kernel (F ∩ G) A B := by
  have expand (X : E → Bool) : kernel F A X = ∑ C ∈ F, character C A * character C X := rfl
  simp only [expand, sum_mul, mul_assoc]
  rw [sum_comm]
  simp only [← mul_sum, kernel_extract]
  rw [kernel, ← filter_mem_eq_inter, sum_filter, mul_sum]
  refine sum_congr rfl fun C _ => ?_
  split <;> ring

/-- Apply the kernel with uniform probability weights on the cube. -/
def project (F : Finset (Finset E)) (f : (E → Bool) → ℝ) (A : E → Bool) : ℝ :=
  (Fintype.card (E → Bool) : ℝ)⁻¹ * ∑ X, kernel F A X * f X

theorem project_character (F : Finset (Finset E)) (C : Finset E) (A : E → Bool) :
    project F (character C) A = if C ∈ F then character C A else 0 := by
  have hc : (Fintype.card (E → Bool) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  have h (X : E → Bool) : kernel F A X * character C X = character C X * kernel F X A := by
    rw [kernel_symm, mul_comm]
  simp only [project, h, kernel_extract]
  split <;> simp [hc]

/-- The normalised operators compose by intersection, hence commute. -/
theorem project_project (F G : Finset (Finset E)) (f : (E → Bool) → ℝ) :
    project F (project G f) = project (F ∩ G) f := by
  funext A
  have hc : (Fintype.card (E → Bool) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  unfold project
  congr 1
  simp only [mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun B _ => ?_
  simp only [mul_left_comm (kernel F A _) (Fintype.card (E → Bool) : ℝ)⁻¹]
  rw [← mul_sum]
  simp only [← mul_assoc, ← sum_mul, kernel_convolution, inv_mul_cancel₀ hc, one_mul]

theorem project_idempotent (F : Finset (Finset E)) (f : (E → Bool) → ℝ) :
    project F (project F f) = project F f := by
  rw [project_project, inter_self]

/-- Unnormalised covariance of translated count differences. Only shared edge
sets contribute; the four entries are evaluated on the response rectangle. -/
theorem response_covariance (F G : Finset (Finset E)) (A B D D' : E → Bool) :
    (∑ X, (neg F (shift X A) - neg F (shift X B)) *
      (neg G (shift X D) - neg G (shift X D'))) =
      (Fintype.card (E → Bool) : ℝ) / 4 *
        (kernel (F ∩ G) A D - kernel (F ∩ G) A D' -
          kernel (F ∩ G) B D + kernel (F ∩ G) B D') := by
  calc
    _ = (1 / 4 : ℝ) * ∑ X, (kernel F B X - kernel F A X) *
          (kernel G X D' - kernel G X D) := by
      rw [mul_sum]
      refine sum_congr rfl fun X _ => ?_
      rw [response, response, kernel_symm F X B, kernel_symm F X A]
      ring
    _ = _ := by
      simp only [sub_mul, mul_sub, sum_sub_distrib, kernel_convolution]
      ring

end NCV.OrbitVII
