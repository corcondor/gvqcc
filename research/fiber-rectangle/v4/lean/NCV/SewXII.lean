import Mathlib.Data.Matrix.Rank
import Mathlib.LinearAlgebra.BilinearForm.Basic
import Mathlib.Tactic.Ring

/-!
# Four-corner rectangles and linear sewing memory

At a nonzero pivot the column space splits as the line of the pivot column
and the span of the anchored rectangles. We keep all rows and columns,
including the zero pivot row and column. Neither the rank argument nor the
bilinear identity requires symmetry or nondegeneracy of the pairing.
-/

noncomputable section
namespace NCV.SewXII
open Submodule

variable {I J V F : Type*}

section Pairing
variable [CommRing F]

/-- The table of two-by-two minors with fixed corner `(a,b)`. -/
def rectangle (K : Matrix I J F) (a : I) (b : J) : Matrix I J F :=
  Matrix.of fun i j => K a b * K i j - K i b * K a j

variable [AddCommGroup V] [Module F V] (B : LinearMap.BilinForm F V) (x : I → V)

/-- Sewing two states, without choosing a basis in the state space. -/
def gram : Matrix I I F := Matrix.of fun i j => B (x i) (x j)

/-- Clear the pivot denominator in the projection away from `x a`. -/
def difference (a i : I) : V :=
  gram B x a a • x i - gram B x i a • x a

/-- Pairing differences gives the four-corner minor times the pivot. -/
theorem pair_difference (a i j : I) :
    B (difference B x a i) (difference B x a j) =
      gram B x a a * (gram B x a a * gram B x i j - gram B x i a * gram B x a j) := by
  simp only [difference, gram, Matrix.of_apply, map_sub, map_smul,
    LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul]
  ring

theorem gram_difference (a : I) :
    gram B (difference B x a) = gram B x a a • rectangle (gram B x) a a := by
  ext i j
  exact pair_difference B x a i j

end Pairing

section Rank
variable [Field F] (K : Matrix I J F) (a : I) (b : J)

/-- The pivot column complements the span of the rectangles. A common nonzero
scale `c` accommodates both minors and the pairing of differences. -/
theorem column_split (hp : K a b ≠ 0) {c : F} (hc : c ≠ 0) :
    let S := span F (Set.range (c • rectangle K a b).col)
    let L := span F {K.col b}
    S ⊔ L = span F (Set.range K.col) ∧ Disjoint S L := by
  intro S L
  let T := span F (Set.range K.col)
  have col (j : J) : (c • rectangle K a b).col j =
      c • (K a b • K.col j - K a j • K.col b) := by
    funext i
    simp only [Matrix.col_apply, Matrix.smul_apply, rectangle, Matrix.of_apply,
      Pi.smul_apply, Pi.sub_apply, smul_eq_mul, mul_comm (K i b)]
  have memT (j : J) : K.col j ∈ T := subset_span (Set.mem_range_self j)
  constructor
  · apply le_antisymm
    · refine sup_le (span_le.mpr ?_) ((span_singleton_le_iff_mem _ _).mpr (memT b))
      rintro _ ⟨j, rfl⟩
      rw [col]
      exact T.smul_mem _ (T.sub_mem (T.smul_mem _ (memT j)) (T.smul_mem _ (memT b)))
    · apply span_le.mpr
      rintro _ ⟨j, rfl⟩
      have hj : (c • rectangle K a b).col j ∈ S ⊔ L :=
        mem_sup_left (subset_span (Set.mem_range_self j))
      have hb : K.col b ∈ S ⊔ L := mem_sup_right (mem_span_singleton_self _)
      rwa [col, smul_mem_iff _ hc, sub_mem_iff_left _ ((S ⊔ L).smul_mem (K a j) hb),
        smul_mem_iff _ hp] at hj
  · have hzero : S ≤ LinearMap.ker (LinearMap.proj a : (I → F) →ₗ[F] F) := by
      apply span_le.mpr
      rintro _ ⟨j, rfl⟩
      simp [rectangle]
    apply disjoint_span_singleton_of_not_mem
    exact fun h => hp (hzero h)

variable [Fintype I] [Fintype J]

theorem rank_scaled_rectangle_add_one (hp : K a b ≠ 0) {c : F} (hc : c ≠ 0) :
    (c • rectangle K a b).rank + 1 = K.rank := by
  obtain ⟨hs, hd⟩ := column_split K a b hp hc
  have hn : K.col b ≠ 0 := fun h => hp (congrFun h a)
  have h := finrank_sup_add_finrank_inf_eq (span F (Set.range (c • rectangle K a b).col))
    (span F {K.col b})
  rw [hs, hd.eq_bot, finrank_bot, add_zero, finrank_span_singleton hn] at h
  rw [Matrix.rank_eq_finrank_span_cols, Matrix.rank_eq_finrank_span_cols]
  exact h.symm

/-- A nonzero pivot costs exactly one dimension. -/
theorem rank_rectangle_add_one (hp : K a b ≠ 0) :
    (rectangle K a b).rank + 1 = K.rank := by
  simpa only [one_smul] using rank_scaled_rectangle_add_one K a b hp one_ne_zero

theorem rank_rectangle (hp : K a b ≠ 0) :
    (rectangle K a b).rank = K.rank - 1 :=
  Nat.eq_sub_of_add_eq (rank_rectangle_add_one K a b hp)

variable {R : Type*} [Fintype R]

/-- Any linear factorization must carry the rectangle rank plus the unit channel. -/
theorem memory_lower_bound (hp : K a b ≠ 0) (P : Matrix I R F) (Q : Matrix R J F)
    (h : K = P * Q) : (rectangle K a b).rank + 1 ≤ Fintype.card R := by
  rw [rank_rectangle_add_one K a b hp, h]
  exact (Matrix.rank_mul_le_left P Q).trans P.rank_le_card_width

variable [AddCommGroup V] [Module F V] (B : LinearMap.BilinForm F V) (x : I → V) (p : I)

theorem rank_gram_difference_add_one (hp : gram B x p p ≠ 0) :
    (gram B (difference B x p)).rank + 1 = (gram B x).rank := by
  rw [gram_difference]
  exact rank_scaled_rectangle_add_one _ _ _ hp hp

theorem rank_gram_difference (hp : gram B x p p ≠ 0) :
    (gram B (difference B x p)).rank = (gram B x).rank - 1 :=
  Nat.eq_sub_of_add_eq (rank_gram_difference_add_one B x p hp)

/-- The exact converse has a rank-one exception: at a zero pivot the entire
paired-difference table vanishes. -/
theorem rank_gram_difference_add_one_iff :
    (gram B (difference B x p)).rank + 1 = (gram B x).rank ↔
      gram B x p p ≠ 0 ∨ (gram B x).rank = 1 := by
  by_cases hp : gram B x p p = 0
  · simp [gram_difference, hp, eq_comm]
  · exact iff_of_true (rank_gram_difference_add_one B x p hp) (.inl hp)

/-- Natural subtraction also permits the zero matrix. -/
theorem rank_gram_difference_iff :
    (gram B (difference B x p)).rank = (gram B x).rank - 1 ↔
      gram B x p p ≠ 0 ∨ (gram B x).rank ≤ 1 := by
  by_cases hp : gram B x p p = 0
  · rw [gram_difference, hp, zero_smul, Matrix.rank_zero, eq_comm, Nat.sub_eq_zero_iff_le]
    simp
  · exact iff_of_true (rank_gram_difference B x p hp) (.inl hp)

theorem gram_memory_lower_bound (hp : gram B x p p ≠ 0) (P : Matrix I R F) (Q : Matrix R I F)
    (h : gram B x = P * Q) :
    (gram B (difference B x p)).rank + 1 ≤ Fintype.card R := by
  rw [rank_gram_difference_add_one B x p hp, h]
  exact (Matrix.rank_mul_le_left P Q).trans P.rank_le_card_width

end Rank
end NCV.SewXII
