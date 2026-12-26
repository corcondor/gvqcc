import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Deterministic endgame of the upper bound

A hard target is described by scalar data for its eligible branches. The row
budget, generic defect bound, and normalized frame estimates are hypotheses;
this file does not establish the random frame event or its matrix consequences.
The upper bound allows any finite mixture on those branches, a relaxation of
exact simulation. Different dimensions and tolerances can use different targets.
-/

namespace NCV.ConverseXIV
open Finset Filter Topology

/-- Counts are cast to reals; `b = (∑ wᵢ)/N` and `x = tr(A)/d`. -/
structure Branch where
  s : ℝ
  rank : ℝ
  b : ℝ
  x : ℝ

variable {k d L η q : ℝ}

/-- No independent support cap is needed: the deficit is `d - rank`. -/
theorem support_le {s r : ℝ} (hr : 0 ≤ r) (hrows : s + r ≤ k * d)
    (hdefect : (d - r) ^ 2 ≤ s) : s ≤ (k - 1) * d + Real.sqrt (k * d) := by
  have h := Real.le_sqrt_of_sq_le (hdefect.trans (show s ≤ k * d by linarith))
  linarith

/-- The edge estimate is required only at positive volume and within the
support cap. `trace_le` includes the zero-volume case. -/
structure Hard (k d L η : ℝ) (E : Set Branch) : Prop where
  rank_nonneg : ∀ z ∈ E, 0 ≤ z.rank
  rows : ∀ z ∈ E, z.s + z.rank ≤ k * d
  defect : ∀ z ∈ E, (d - z.rank) ^ 2 ≤ z.s
  trace_le : ∀ z ∈ E, z.x ≤ (1 + η) * z.b
  edge : ∀ z ∈ E, z.s ≤ (k - 1) * d + Real.sqrt (k * d) →
    0 < z.b → (L - η) * z.b ≤ 1 + η

variable {E : Set Branch}

theorem Hard.branch_le (h : Hard k d L η E) (hη : 0 < η) (hlt : η < L)
    {z : Branch} (hz : z ∈ E) : z.x ≤ (1 + η) ^ 2 / (L - η) := by
  have hL := sub_pos.mpr hlt
  have hs := support_le (h.rank_nonneg z hz) (h.rows z hz) (h.defect z hz)
  have hb : (L - η) * z.b ≤ 1 + η := by
    by_cases hp : 0 < z.b
    · exact h.edge z hz hs hp
    · exact (mul_nonpos_of_nonneg_of_nonpos hL.le (le_of_not_gt hp)).trans (by positivity)
  apply (le_div_iff₀ hL).mpr
  calc
    _ ≤ ((1 + η) * z.b) * (L - η) := mul_le_mul_of_nonneg_right (h.trace_le z hz) hL.le
    _ = (1 + η) * ((L - η) * z.b) := by ring
    _ ≤ (1 + η) * (1 + η) := mul_le_mul_of_nonneg_left hb (by positivity)
    _ = _ := (sq _).symm

/-- Quantitative bound for any finite law; zero-probability branches need
not satisfy the hard-instance conditions. -/
theorem Hard.average_le (h : Hard k d L η E) (hη : 0 < η) (hlt : η < L)
    {I : Type*} [Fintype I] (p : I → ℝ) (z : I → Branch)
    (hp : ∀ i, 0 ≤ p i) (hsum : ∑ i, p i = 1) (hz : ∀ i, 0 < p i → z i ∈ E) :
    ∑ i, p i * (z i).x ≤ (1 + η) ^ 2 / (L - η) := by
  calc
    _ ≤ ∑ i, p i * ((1 + η) ^ 2 / (L - η)) := by
      refine sum_le_sum fun i _ => ?_
      rcases (hp i).eq_or_lt with hi | hi
      · simp [← hi]
      · exact mul_le_mul_of_nonneg_left (h.branch_le hη hlt (hz i hi)) hi.le
    _ = _ := by rw [← sum_mul, hsum, one_mul]

/-- The relaxed set of success probabilities ignores the individual target
label constraints but retains the normalized trace of every finite mixture. -/
def mixtureValues (E : Set Branch) : Set ℝ :=
  {a : ℝ | ∃ (n : ℕ) (p : Fin n → ℝ) (z : Fin n → Branch),
    (∀ i, 0 ≤ p i) ∧ (∑ i, p i) = 1 ∧ (∀ i, 0 < p i → z i ∈ E) ∧
    a = ∑ i, p i * (z i).x}

noncomputable def value (E : Set Branch) : ℝ := sSup (mixtureValues E)

theorem Hard.mixture_le (h : Hard k d L η E) (hη : 0 < η) (hlt : η < L) :
    ∀ a ∈ mixtureValues E, a ≤ (1 + η) ^ 2 / (L - η) := by
  rintro _ ⟨n, p, z, hp, hsum, hz, rfl⟩
  exact h.average_le hη hlt p z hp hsum hz

theorem Hard.value_le (h : Hard k d L η E) (hη : 0 < η) (hlt : η < L) :
    value E ≤ (1 + η) ^ 2 / (L - η) := by
  have hL := sub_pos.mpr hlt
  exact Real.sSup_le (h.mixture_le hη hlt) (by positivity)

/-- A bridge to the worst-case optimum. For a family of exact success sets
`S`, it suffices to relax a single target `t` to the scalar branch model.
Neither optimal success nor the worst target needs to be attained. -/
theorem Hard.worst_le_value (h : Hard k d L η E) (hη : 0 < η) (hlt : η < L)
    {T : Type*} (S : T → Set ℝ) (t : T) (hn : ∀ i, ∀ a ∈ S i, 0 ≤ a)
    (hne : (S t).Nonempty) (hrelax : S t ⊆ mixtureValues E) :
    (⨅ i, sSup (S i)) ≤ value E := by
  have hb : BddBelow (Set.range fun i => sSup (S i)) := by
    refine ⟨0, ?_⟩
    rintro _ ⟨i, rfl⟩
    exact Real.sSup_nonneg (hn i)
  have hu : BddAbove (mixtureValues E) := ⟨_, fun _ ha => h.mixture_le hη hlt _ ha⟩
  exact (ciInf_le hb t).trans (csSup_le_csSup hu hne hrelax)

/-- A strict improvement over `1/L` is excluded for every sufficiently small
positive error. The cutoff is explicit and independent of dimension. -/
theorem cutoff (hL : 0 < L) (hq : 1 / L < q) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ η : ℝ, 0 < η → η < ε → η < L ∧ (1 + η) ^ 2 / (L - η) < q := by
  have hq0 : 0 < q := (one_div_pos.mpr hL).trans hq
  have hqL : 0 < q * L - 1 := sub_pos.mpr ((div_lt_iff₀ hL).mp hq)
  have hp : 0 < q + 3 := by positivity
  refine ⟨min L (min 1 ((q * L - 1) / (q + 3))), by positivity, fun η hη h => ?_⟩
  simp only [lt_min_iff] at h
  refine ⟨h.1, (div_lt_iff₀ (sub_pos.mpr h.1)).mpr ?_⟩
  nlinarith [(lt_div_iff₀ hp).mp h.2.2, mul_lt_mul_of_pos_left h.2.1 hη]

/-- Arbitrarily accurate hard targets suffice to bound a universal guarantee,
even if the relaxed optimum of an individual target is not attained. -/
theorem universal_le (hL : 0 < L)
    (hard : ∀ ε : ℝ, 0 < ε → ∃ (d η : ℝ) (E : Set Branch),
      0 < η ∧ η < ε ∧ Hard k d L η E ∧ q ≤ value E) : q ≤ 1 / L := by
  by_contra! hq
  obtain ⟨ε, hε, hcut⟩ := cutoff hL hq
  obtain ⟨d, η, E, hη, he, h, hq'⟩ := hard ε hε
  obtain ⟨hlt, hlt'⟩ := hcut η hη he
  exact (not_lt_of_ge (hq'.trans (h.value_le hη hlt))) hlt'

/-- `Q j` denotes the worst-case optimal success in dimension `j+1`. Given
an independent lower bound and sufficiently accurate hard targets in every
large dimension, the infimum and limit agree. -/
theorem infimum_and_limit (hL : 0 < L) (Q : ℕ → ℝ) (lower : ∀ j, 1 / L ≤ Q j)
    (hard : ∀ ε : ℝ, 0 < ε → ∀ᶠ j : ℕ in atTop, ∃ (η : ℝ) (E : Set Branch),
      0 < η ∧ η < ε ∧ Hard k (↑j + 1) L η E ∧ Q j ≤ value E) :
    (⨅ j, Q j) = 1 / L ∧ Tendsto Q atTop (𝓝 (1 / L)) := by
  constructor
  · refine le_antisymm (universal_le (k := k) hL ?_) (le_ciInf lower)
    intro ε hε
    obtain ⟨j, η, E, hη, he, h, hq⟩ := (hard ε hε).exists
    have hb : BddBelow (Set.range Q) := ⟨1 / L, by rintro _ ⟨i, rfl⟩; exact lower i⟩
    exact ⟨↑j + 1, η, E, hη, he, h, (ciInf_le hb j).trans hq⟩
  · refine tendsto_order.mpr ⟨fun a ha => Eventually.of_forall (fun j => ha.trans_le (lower j)), ?_⟩
    intro q hq
    obtain ⟨ε, hε, hcut⟩ := cutoff hL hq
    refine (hard ε hε).mono ?_
    rintro j ⟨η, E, hη, he, h, hj⟩
    obtain ⟨hlt, hlt'⟩ := hcut η hη he
    exact (hj.trans (h.value_le hη hlt)).trans_lt hlt'

/-- Convert the edge constant to the success factor used by the sampler. -/
theorem reciprocal_edge {a : ℝ} (ha : 0 < a) :
    1 / (1 + 1 / Real.sqrt a) ^ 2 = (Real.sqrt a / (1 + Real.sqrt a)) ^ 2 := by
  have hs := Real.sqrt_pos.mpr ha
  rw [← one_div_pow, one_add_div hs.ne', one_div, inv_div, add_comm (Real.sqrt a)]

/-- Specialization to the aspect ratio `a = k - 1`. The independent lower
bound is expressed exactly in the form returned by the adaptive sampler. -/
theorem sharp_limit (hk : 1 < k) (Q : ℕ → ℝ)
    (lower : ∀ j, (Real.sqrt (k - 1) / (1 + Real.sqrt (k - 1))) ^ 2 ≤ Q j)
    (hard : ∀ ε : ℝ, 0 < ε → ∀ᶠ j : ℕ in atTop, ∃ (η : ℝ) (E : Set Branch),
      0 < η ∧ η < ε ∧ Hard k (↑j + 1) ((1 + 1 / Real.sqrt (k - 1)) ^ 2) η E ∧
      Q j ≤ value E) :
    (⨅ j, Q j) = (Real.sqrt (k - 1) / (1 + Real.sqrt (k - 1))) ^ 2 ∧
    Tendsto Q atTop (𝓝 ((Real.sqrt (k - 1) / (1 + Real.sqrt (k - 1))) ^ 2)) := by
  have ha := sub_pos.mpr hk
  rw [← reciprocal_edge ha]
  exact infimum_and_limit (by positivity) Q (by rwa [reciprocal_edge ha]) hard

end NCV.ConverseXIV
