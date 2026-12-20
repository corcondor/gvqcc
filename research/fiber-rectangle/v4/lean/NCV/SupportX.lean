import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Pi

/-!
# A support criterion for vanishing closed cubic contractions

Every edge has two ends and every vertex has three ports. A bijection between
these sets of incidences allows loops and parallel edges, with each edge factor
used exactly once. The support argument is termwise and does not require the
vertex tensor or the edge matrix to be symmetric. The empty diagram is excluded
from the vanishing statement: its contraction is the empty product, one.
-/

noncomputable section
namespace NCV.SupportX
open Finset

/-- A choice of ordering of the two ends of each edge and the three ports of
each vertex is implicit in this representation. -/
abbrev Pairing (V E : Type*) := (E × Fin 2) ≃ (V × Fin 3)

variable {α V E : Type*}

/-- Only strictly positive total weights occur at a vertex. -/
def PositiveSupport (w : α → ℤ) (T : α → α → α → ℂ) : Prop :=
  ∀ i j k, T i j k ≠ 0 → 0 < w i + w j + w k

/-- Nonzero matrix entries join opposite weights, including zero to zero. -/
def OppositeSupport (w : α → ℤ) (B : α → α → ℂ) : Prop :=
  ∀ i j, B i j ≠ 0 → w i + w j = 0

variable [Fintype V] [Fintype E] (p : Pairing V E)
    (T : α → α → α → ℂ) (B : α → α → ℂ)

/-- The contribution from one labeling of all ports. -/
def term (x : V × Fin 3 → α) : ℂ :=
  (∏ v, T (x (v, 0)) (x (v, 1)) (x (v, 2))) *
  (∏ e, B (x (p (e, 0))) (x (p (e, 1))))

/-- Contract each pair of ports with `B`, summing over all port labels. -/
def contraction [Fintype α] : ℂ := by
  classical
  exact ∑ x : V × Fin 3 → α, term p T B x

/-- Counting port weights by vertices or by edges gives the same sum. -/
theorem total_weight (f : V × Fin 3 → ℤ) :
    (∑ v, (f (v, 0) + f (v, 1) + f (v, 2))) =
    ∑ e, (f (p (e, 0)) + f (p (e, 1))) := by
  simpa only [Fintype.sum_prod_type, Fin.sum_univ_two, Fin.sum_univ_three] using
    (p.sum_comp f).symm

/-- The empty diagram has one labeling, so nonemptiness is essential. -/
theorem contraction_empty [Fintype α] [IsEmpty V] : contraction p T B = 1 := by
  classical
  letI : IsEmpty E := ⟨fun e => isEmptyElim (p (e, 0)).1⟩
  simp [contraction, term]

variable [Nonempty V] {T B} {w : α → ℤ}

/-- A surviving labeling would have both strictly positive and zero total
weight. No cancellation between distinct labelings is needed. -/
theorem term_eq_zero (hT : PositiveSupport w T) (hB : OppositeSupport w B)
    (x : V × Fin 3 → α) : term p T B x = 0 := by
  by_contra h
  obtain ⟨hv, he⟩ := mul_ne_zero_iff.mp h
  have hpos : 0 < ∑ v, (w (x (v, 0)) + w (x (v, 1)) + w (x (v, 2))) :=
    sum_pos (fun v hv' => hT _ _ _ (prod_ne_zero_iff.mp hv v hv')) univ_nonempty
  have hzero : (∑ e, (w (x (p (e, 0))) + w (x (p (e, 1))))) = 0 :=
    sum_eq_zero fun e he' => hB _ _ (prod_ne_zero_iff.mp he e he')
  exact hpos.ne' ((total_weight p (fun a => w (x a))).trans hzero)

/-- Every nonempty closed cubic diagram evaluates to zero under the two
support conditions. -/
theorem contraction_eq_zero [Fintype α] (hT : PositiveSupport w T)
    (hB : OppositeSupport w B) : contraction p T B = 0 := by
  classical
  exact sum_eq_zero fun x _ => term_eq_zero p hT hB x

/-! ## Dimension three, in a basis of weights `1, 0, -1` -/

/-- The two adjacent transpositions generate all permutations of three slots. -/
structure SymmetricCubic (T : α → α → α → ℂ) : Prop where
  swap12 : ∀ i j k, T i j k = T j i k
  swap23 : ∀ i j k, T i j k = T i k j

/-- Weights of an isotropic pair (indices `0, 2`) and a middle vector (`1`). -/
def weight3 (i : Fin 3) : ℤ := 1 - (i.val : ℤ)

/-- The edge form must be supported on the anti-diagonal. -/
theorem oppositeSupport_three_iff (B : Fin 3 → Fin 3 → ℂ) :
    OppositeSupport weight3 B ↔ ∀ i j, B i j ≠ 0 → i.val + j.val = 2 := by
  unfold OppositeSupport weight3
  constructor <;> intro h i j hij <;> have := h i j hij <;> omega

/-- For a symmetric cubic it suffices to test nondecreasing triples. -/
private theorem positive_of_sorted {T : Fin 3 → Fin 3 → Fin 3 → ℂ}
    (hs : SymmetricCubic T)
    (h : ∀ i j k, i ≤ j → j ≤ k → T i j k ≠ 0 →
      0 < weight3 i + weight3 j + weight3 k) : PositiveSupport weight3 T := by
  have first (i j k : Fin 3) (hij : i ≤ j) (hik : i ≤ k) :
      T i j k ≠ 0 → 0 < weight3 i + weight3 j + weight3 k := by
    rcases le_total j k with hjk | hkj
    · exact h i j k hij hjk
    · rw [hs.swap23 i j k, add_right_comm]
      exact h i k j hik hkj
  intro i j k
  have least : (i ≤ j ∧ i ≤ k) ∨ (j ≤ i ∧ j ≤ k) ∨ (k ≤ i ∧ k ≤ j) := by omega
  rcases least with ⟨hij, hik⟩ | ⟨hji, hjk⟩ | ⟨hki, hkj⟩
  · exact first i j k hij hik
  · rw [hs.swap12 i j k, add_comm (weight3 i) (weight3 j)]
    exact first j i k hji hjk
  · rw [hs.swap23 i j k, hs.swap12 i k j, add_right_comm, add_comm (weight3 i) (weight3 k)]
    exact first k i j hki hkj

/-- Among the ten nondecreasing triples, precisely `000, 001, 002, 011`
have positive weight. The other six coefficients must vanish. -/
theorem positiveSupport_three_iff {T : Fin 3 → Fin 3 → Fin 3 → ℂ} (hs : SymmetricCubic T) :
    PositiveSupport weight3 T ↔
      T 0 1 2 = 0 ∧ T 0 2 2 = 0 ∧ T 1 1 1 = 0 ∧
      T 1 1 2 = 0 ∧ T 1 2 2 = 0 ∧ T 2 2 2 = 0 := by
  constructor
  · intro h
    have hz (i j k : Fin 3) (hijk : 3 ≤ i.val + j.val + k.val) : T i j k = 0 := by
      by_contra hne
      have := h i j k hne
      unfold weight3 at this
      omega
    exact ⟨hz 0 1 2 (by decide), hz 0 2 2 (by decide), hz 1 1 1 (by decide),
      hz 1 1 2 (by decide), hz 1 2 2 (by decide), hz 2 2 2 (by decide)⟩
  · rintro ⟨h012, h022, h111, h112, h122, h222⟩
    apply positive_of_sorted hs
    intro i j k hij hjk hne
    unfold weight3
    by_contra h
    have cases : (i = 0 ∧ j = 1 ∧ k = 2) ∨ (i = 0 ∧ j = 2 ∧ k = 2) ∨
        (i = 1 ∧ j = 1 ∧ k = 1) ∨ (i = 1 ∧ j = 1 ∧ k = 2) ∨
        (i = 1 ∧ j = 2 ∧ k = 2) ∨ (i = 2 ∧ j = 2 ∧ k = 2) := by omega
    apply hne
    rcases cases with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ |
      ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;> assumption

/-- The standard symmetric edge matrix in this basis. -/
def antiDiag3 (i j : Fin 3) : ℂ := if i.val + j.val = 2 then 1 else 0

/-- The six forbidden entries suffice for every closed nonempty pairing
with the standard anti-diagonal form, regardless of the other four entries. -/
theorem contraction_three_eq_zero {T : Fin 3 → Fin 3 → Fin 3 → ℂ} (hs : SymmetricCubic T)
    (h : T 0 1 2 = 0 ∧ T 0 2 2 = 0 ∧ T 1 1 1 = 0 ∧
      T 1 1 2 = 0 ∧ T 1 2 2 = 0 ∧ T 2 2 2 = 0) : contraction p T antiDiag3 = 0 := by
  apply contraction_eq_zero p ((positiveSupport_three_iff hs).mpr h)
  rw [oppositeSupport_three_iff]
  intro i j hij
  exact of_not_not fun hne => hij (if_neg hne)

end NCV.SupportX
