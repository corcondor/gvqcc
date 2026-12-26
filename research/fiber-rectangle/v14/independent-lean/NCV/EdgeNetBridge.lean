import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.Floor.Semiring
import Mathlib.Data.Fintype.Pi
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Internal grid nets and deterministic edge extension

This is the finite-net part of the uniform weighted-frame edge estimate in
Part XIV: a capped set of nonnegative weights admits a finite *internal* net
of the stated cardinality and L1 radius. A uniform linear-score lower bound
on that net extends to all weights. No random-matrix or concentration
hypotheses are claimed by this module.
-/

namespace NCV.EdgeNetBridge
open Finset
noncomputable section

variable {J U : Type*} [Fintype J]

/-- Two nonnegative points in one grid bin differ by at most its width. -/
theorem same_bin {x y δ : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hδ : 0 < δ)
    (h : ⌊x / δ⌋₊ = ⌊y / δ⌋₊) : |x-y| ≤ δ := by
  have xl := Nat.floor_le (div_nonneg hx hδ.le)
  have yl := Nat.floor_le (div_nonneg hy hδ.le)
  have xh := Nat.lt_floor_add_one (x / δ)
  have yh := Nat.lt_floor_add_one (y / δ)
  rw [h] at xl xh
  have hxy : (x-y)/δ < 1 := by rw [sub_div]; linarith
  have hyx : (y-x)/δ < 1 := by rw [sub_div]; linarith
  apply abs_le.mpr
  constructor
  · have hh := (div_lt_iff₀ hδ).mp hyx
    linarith
  · have hh := (div_lt_iff₀ hδ).mp hxy
    linarith

def l1 (x y : J → ℝ) : ℝ := ∑ i, |x i - y i|

/-- Choose one actual point in each occupied box. The chosen net remains
inside the original constraint set: a simplex constraint is not lost by
rounding. This gives a rigorous finite cardinality bound. -/
theorem internal_grid_net (S : Set (J → ℝ)) {C δ : ℝ} (hδ : 0 < δ)
    (hS : ∀ x ∈ S, ∀ i, 0 ≤ x i ∧ x i ≤ C) :
    ∃ T : Finset (J → ℝ),
      T.card ≤ (⌊C/δ⌋₊+1) ^ Fintype.card J ∧
      (∀ x ∈ T, x ∈ S) ∧
      ∀ x ∈ S, ∃ y ∈ T, l1 x y ≤ (Fintype.card J : ℝ) * δ := by
  classical
  let N := ⌊C/δ⌋₊+1
  let code (x : S) (i : J) : Fin N :=
    ⟨⌊(x : J → ℝ) i / δ⌋₊, Nat.lt_succ_of_le <|
      Nat.floor_le_floor (div_le_div_of_nonneg_right
        (hS x x.property i).2 hδ.le)⟩
  let occupied : Finset (J → Fin N) :=
    univ.filter (fun g => ∃ x : S, code x = g)
  have hocc (g : occupied) : ∃ x : S, code x = g :=
    (mem_filter.mp g.property).2
  choose f hf using hocc
  let T : Finset (J → ℝ) := univ.image (fun g : occupied => ((f g : S) : J → ℝ))
  refine ⟨T, ?_, ?_, ?_⟩
  · calc
      T.card ≤ Fintype.card occupied := by
        simpa [T] using (card_image_le (s := (univ : Finset occupied))
          (f := fun g => ((f g : S) : J → ℝ)))
      _ = occupied.card := Fintype.card_coe _
      _ ≤ Fintype.card (J → Fin N) := by
        simpa [occupied] using card_filter_le (univ : Finset (J → Fin N))
          (fun g => ∃ x : S, code x = g)
      _ = _ := by simp [N]
  · intro x hx
    obtain ⟨g, _, hg⟩ := mem_image.mp hx
    rw [← hg]
    exact (f g).property
  · intro x hx
    let X : S := ⟨x,hx⟩
    let g : occupied :=
      ⟨code X, mem_filter.mpr ⟨mem_univ _, ⟨X,rfl⟩⟩⟩
    let y := ((f g : S) : J → ℝ)
    refine ⟨y, mem_image.mpr ⟨g, mem_univ _, rfl⟩, ?_⟩
    unfold l1
    calc
      _ ≤ ∑ _i : J, δ := by
        apply sum_le_sum
        intro i _
        have hh := congrArg (fun k : J → Fin N => (k i).val) (hf g)
        change ⌊y i / δ⌋₊ = ⌊x i / δ⌋₊ at hh
        exact same_bin (hS x hx i).1 (hS y (f g).property i).1 hδ hh.symm
      _ = _ := by simp [nsmul_eq_mul]

def score (a x : J → ℝ) : ℝ := ∑ i, x i * a i

/-- A bounded coefficient test loses at most C times L1 distance.
For one unit-vector matrix test, the coefficients are `|g_i†u|²`. -/
theorem score_stability (a x y : J → ℝ) (C : ℝ) (ha : ∀ i, |a i| ≤ C) :
    score a y - C * l1 x y ≤ score a x := by
  unfold score l1
  have h :
      (∑ i, y i * a i) - (∑ i, x i * a i) ≤ C * ∑ i, |x i - y i| := by
    calc
      _ = ∑ i, (y i - x i)*a i := by
        rw [← sum_sub_distrib]
        apply sum_congr rfl
        intro i _
        ring
      _ ≤ ∑ i, C * |x i - y i| := by
        apply sum_le_sum
        intro i _
        calc
          _ ≤ |(y i - x i)*a i| := le_abs_self _
          _ = |x i - y i| * |a i| := by rw [abs_mul, abs_sub_comm]
          _ ≤ |x i - y i| * C := mul_le_mul_of_nonneg_left (ha i) (abs_nonneg _)
          _ = _ := mul_comm _ _
      _ = _ := by rw [← mul_sum]
  linarith

/-- Deterministic extension of a net certificate to every allowed weight.
Different net points may use different witnesses (e.g., different vectors).
The remaining random-frame theorem must supply the net certificate. -/
theorem uniform_from_grid (S : Set (J → ℝ)) {C δ K L : ℝ}
    (hδ : 0 < δ) (hK : 0 ≤ K)
    (hS : ∀ x ∈ S, ∀ i, 0 ≤ x i ∧ x i ≤ C)
    (a : U → J → ℝ) (ha : ∀ u i, |a u i| ≤ K) :
    ∃ T : Finset (J → ℝ),
      T.card ≤ (⌊C/δ⌋₊+1)^Fintype.card J ∧
      (∀ y ∈ T, y ∈ S) ∧
      ((∀ y ∈ T, ∃ u, L ≤ score (a u) y) →
        ∀ x ∈ S, ∃ u, L-K*((Fintype.card J : ℝ)*δ) ≤ score (a u) x) := by
  obtain ⟨T, hc, hsub, hnet⟩ := internal_grid_net S hδ hS
  refine ⟨T,hc,hsub,fun hT x hx => ?_⟩
  obtain ⟨y,hy,hd⟩ := hnet x hx
  obtain ⟨u,hu⟩ := hT y hy
  refine ⟨u, ?_⟩
  have hs := score_stability (a u) x y K (ha u)
  have hD := mul_le_mul_of_nonneg_left hd hK
  linarith

end
end NCV.EdgeNetBridge

#print axioms NCV.EdgeNetBridge.same_bin
#print axioms NCV.EdgeNetBridge.internal_grid_net
#print axioms NCV.EdgeNetBridge.score_stability
#print axioms NCV.EdgeNetBridge.uniform_from_grid
