import Mathlib.Data.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Data.Complex.BigOperators
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Lean.Elab.Tactic.Omega
import NCV.RankXIII

/-!
# Deterministic bridge for the raw-readout converse

This module turns the exact readout model into nonnegative ray weights and
a provable bound on the number of successful labels plus residual matrix rank.
It independently establishes the row-budget input to ConverseXIV.Hard.
The generic random-frame defect and uniform edge-event remain to be proved.
-/

namespace NCV.ReadoutConverseBridge
open Matrix Finset ComplexConjugate
open scoped Matrix ComplexOrder

noncomputable section

variable {R I Z : Type*} [Fintype R] [Fintype I] [Fintype Z]
variable [DecidableEq I]
variable {d : ℕ}

def outer (v : Fin d → ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  vecMulVec v (star v)

def rowEffect (V : Matrix R (Fin d) ℂ) (r : R) :
    Matrix (Fin d) (Fin d) ℂ := outer (star (V r))

def labelEffect (V : Matrix R (Fin d) ℂ) (label : R → Option I) (i : I) :
    Matrix (Fin d) (Fin d) ℂ :=
  ∑ r, if label r = some i then rowEffect V r else 0

def failureEffect (V : Matrix R (Fin d) ℂ) (label : R → Option I) :
    Matrix (Fin d) (Fin d) ℂ :=
  ∑ r, if label r = none then rowEffect V r else 0

/-- The Gram effect of any subset of rows has rank no larger than
the subset's cardinality. -/
theorem filtered_rank_le (V : Matrix R (Fin d) ℂ) (P : R → Prop)
    [DecidablePred P] :
    (∑ r, if P r then rowEffect V r else 0).rank ≤ (univ.filter P).card := by
  classical
  let M : Matrix {r : R // P r} (Fin d) ℂ := fun r i => V r i
  have h : Mᴴ * M = ∑ r, if P r then rowEffect V r else 0 := by
    ext i j
    have hit (r : R) :
        (if P r then rowEffect V r else 0) i j =
          if P r then star (V r i) * V r j else 0 := by
      by_cases hr : P r <;> simp [hr, rowEffect, outer, vecMulVec_apply]
    simp only [Matrix.mul_apply, conjTranspose_apply, M, Matrix.sum_apply, hit,
      ← Finset.sum_filter, ← Finset.sum_subtype_eq_sum_filter, Finset.subtype_univ]
  rw [← h]
  refine (Matrix.rank_mul_le_right _ M).trans (M.rank_le_card_height.trans ?_)
  rw [Fintype.card_subtype]

/-- If each active label occurs among the successful raw rows, the number
of active labels plus rank of the failure effect is at most the total raw
readout register size. Zero rows and redundant labels are allowed. -/
theorem raw_budget (V : Matrix R (Fin d) ℂ) (label : R → Option I)
    (active : Finset I)
    (hactive : ∀ i ∈ active, ∃ r, label r = some i) :
    active.card + (failureEffect V label).rank ≤ Fintype.card R := by
  classical
  let S := univ.filter (fun r : R => label r ≠ none)
  have hsub : active.image Option.some ⊆ S.image label := by
    intro x hx
    obtain ⟨i, hi, rfl⟩ := mem_image.mp hx
    obtain ⟨r, hr⟩ := hactive i hi
    apply mem_image.mpr
    exact ⟨r, mem_filter.mpr ⟨mem_univ _, by simp [hr]⟩, hr⟩
  have hs : active.card ≤ S.card := by
    calc
      active.card = (active.image Option.some).card :=
        (card_image_of_injective _ (Option.some_injective I)).symm
      _ ≤ (S.image label).card := card_le_card hsub
      _ ≤ S.card := card_image_le
  have hf : (failureEffect V label).rank ≤
      (univ.filter (fun r : R => label r = none)).card :=
    filtered_rank_le V (fun r => label r = none)
  have hcount := filter_card_add_filter_neg_card_eq_card
    (s := (univ : Finset R)) (fun r => label r = none)
  change (univ.filter fun r : R => label r = none).card + S.card =
    univ.card at hcount
  rw [card_univ] at hcount
  omega

/-- Summing success effects and the failure effect gives precisely the
raw Gram matrix, without any assumption on the labels. -/
theorem raw_total (V : Matrix R (Fin d) ℂ) (label : R → Option I) :
    (∑ i, labelEffect V label i) + failureEffect V label = Vᴴ * V := by
  classical
  unfold labelEffect failureEffect
  rw [sum_comm, ← sum_add_distrib]
  have hterm (r : R) :
      (∑ i, if label r = some i then rowEffect V r else 0) +
        (if label r = none then rowEffect V r else 0) = rowEffect V r := by
    cases h : label r with
    | none => simp [h]
    | some i => simp [h]
  simp_rw [hterm]
  ext a b
  simp only [Matrix.sum_apply, rowEffect, outer, vecMulVec_apply,
    Pi.star_apply, star_star, Matrix.mul_apply, conjTranspose_apply]

/-- Weighted success law: at positive-probability seeds, every raw row
assigned to a rank-one target label is parallel to that target vector.
The `RankXIII.branch_parallel` lemma is applied to a single finite family
indexed by seeds × raw rows, with real square-root branch weights. -/
theorem weighted_raw_parallel (p : Z → ℝ) (hp : ∀ z, 0 ≤ p z)
    (V : Z → Matrix R (Fin d) ℂ) (label : Z → R → Option I)
    (v : Fin d → ℂ) (a : Fin d) (hva : v a ≠ 0)
    (i : I) (q : ℝ)
    (h : ∑ z, p z • labelEffect (V z) (label z) i = q • outer v)
    (z : Z) (r : R) (hz : 0 < p z) (hr : label z r = some i) :
    ∃ c : ℂ, star (V z r) = c • v := by
  classical
  let K (w : Z × R) : Matrix (Fin d) (Fin 1) ℂ :=
    Matrix.replicateCol (Fin 1)
      (if label w.1 w.2 = some i then Real.sqrt (p w.1) • star (V w.1 w.2) else 0)
  let T : Matrix (Fin d) (Fin 1) ℂ := Matrix.replicateCol (Fin 1) v
  have hterm (z' : Z) (r' : R) (x y : Fin d) (b c : Fin 1) :
      K (z',r') x b * conj (K (z',r') y c) =
      p z' • (if label z' r' = some i then rowEffect (V z') r' x y else 0) := by
    by_cases hl : label z' r' = some i
    · simp only [K, hl, if_true, Matrix.replicateCol_apply, Pi.smul_apply,
        Pi.star_apply, Complex.real_smul, map_mul, Complex.conj_ofReal, Complex.star_def,
        Complex.conj_conj, rowEffect, outer, vecMulVec_apply, star_star]
      have hs : ((Real.sqrt (p z') : ℂ) * (Real.sqrt (p z') : ℂ)) = (p z' : ℂ) := by
        rw [← Complex.ofReal_mul, ← pow_two, Real.sq_sqrt (hp z')]
      calc
        _ = ((Real.sqrt (p z') : ℂ) * (Real.sqrt (p z') : ℂ)) *
          (conj (V z' r' x) * V z' r' y) := by ring
        _ = _ := by rw [hs]
    · simp [K, hl]
  have he : ∑ w, NCV.RankXIII.projector (K w) =
      (q : ℂ) • NCV.RankXIII.projector T := by
    ext ⟨x,b⟩ ⟨y,c⟩
    simp only [Matrix.sum_apply, NCV.RankXIII.projector, Matrix.of_apply,
      Matrix.smul_apply, smul_eq_mul, Fintype.sum_prod_type]
    simp_rw [hterm]
    simp only [← Finset.smul_sum]
    have hh := congrArg (fun M : Matrix (Fin d) (Fin d) ℂ => M x y) h
    have hite (z' : Z) (r' : R) :
        (if label z' r' = some i then rowEffect (V z') r' else 0) x y =
          if label z' r' = some i then rowEffect (V z') r' x y else 0 := by
      by_cases hl : label z' r' = some i <;> simp [hl]
    simpa only [labelEffect, Matrix.sum_apply, Matrix.smul_apply, hite, T,
      Matrix.replicateCol_apply, outer, vecMulVec_apply, Pi.star_apply,
      Complex.star_def, Complex.real_smul] using hh
  have par := NCV.RankXIII.branch_parallel K T he a 0
      (show T a 0 ≠ 0 from hva) (z,r)
  let C := K (z,r) a 0 / T a 0
  have hs : (Real.sqrt (p z) : ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.mpr (Real.sqrt_pos.mpr hz).ne'
  refine ⟨(Real.sqrt (p z) : ℂ)⁻¹ * C, funext fun j => ?_⟩
  have hj := congrArg (fun M : Matrix (Fin d) (Fin 1) ℂ => M j 0) par
  have hh : (Real.sqrt (p z) : ℂ) * star (V z r j) = C * v j := by
    change (K (z,r)) j 0 = (C • T) j 0 at hj
    simpa only [K, hr, if_true, Matrix.replicateCol_apply, Pi.smul_apply,
      Pi.star_apply, Complex.real_smul, Matrix.smul_apply, smul_eq_mul, T] using hj
  change star (V z r j) = ((Real.sqrt (p z) : ℂ)⁻¹ * C) * v j
  calc
    _ = (Real.sqrt (p z) : ℂ)⁻¹ *
        ((Real.sqrt (p z) : ℂ) * star (V z r j)) := by
        rw [← mul_assoc, inv_mul_cancel₀ hs, one_mul]
    _ = _ := by rw [hh, mul_assoc]


/-- A scalar multiple of one ray gives a norm-square multiple of its outer
product. -/
theorem outer_smul (c : ℂ) (v : Fin d → ℂ) :
    outer (c • v) = Complex.normSq c • outer v := by
  ext i j
  simp only [outer, vecMulVec_apply, Pi.smul_apply, Pi.star_apply,
    Matrix.smul_apply, Complex.real_smul, smul_eq_mul, Complex.star_def, map_mul]
  rw [← Complex.mul_conj]
  ring

theorem outer_ne_zero (v : Fin d → ℂ) (hv : v ≠ 0) : outer v ≠ 0 := by
  intro h
  obtain ⟨a,ha⟩ := Function.ne_iff.mp hv
  have he := congrArg (fun M : Matrix (Fin d) (Fin d) ℂ => M a a) h
  simp only [outer, vecMulVec_apply, Pi.star_apply, Matrix.zero_apply] at he
  exact (mul_ne_zero ha (star_ne_zero.mpr ha)) he

/-- Every positive-probability branch transfers successful effects into
nonnegative weights on the original target rays. -/
theorem weighted_raw_weights (p : Z → ℝ) (hp : ∀ z, 0 ≤ p z)
    (V : Z → Matrix R (Fin d) ℂ) (label : Z → R → Option I)
    (v : I → Fin d → ℂ) (hv : ∀ i, v i ≠ 0) (q : ℝ)
    (h : ∀ i, ∑ z, p z • labelEffect (V z) (label z) i = q • outer (v i))
    (z : Z) (hz : 0 < p z) :
    ∃ w : I → ℝ, ∀ i, 0 ≤ w i ∧
      labelEffect (V z) (label z) i = w i • outer (v i) := by
  classical
  have hnv (i : I) : ∃ a, v i a ≠ 0 := by
    obtain ⟨a,ha⟩ := Function.ne_iff.mp (hv i)
    exact ⟨a,ha⟩
  choose a ha using hnv
  have hh (i : I) (r : R) : ∃ c : ℂ,
      (if label z r = some i then rowEffect (V z) r else 0) =
        Complex.normSq c • outer (v i) := by
    by_cases hl : label z r = some i
    · obtain ⟨c,hc⟩ := weighted_raw_parallel p hp V label (v i) (a i)
        (ha i) i q (h i) z r hz hl
      refine ⟨c,?_⟩
      rw [if_pos hl,rowEffect,hc,outer_smul]
    · exact ⟨0, by simp [hl]⟩
  choose c hc using hh
  refine ⟨fun i => ∑ r, Complex.normSq (c i r), fun i => ⟨sum_nonneg
    (fun r _ => Complex.normSq_nonneg _), ?_⟩⟩
  unfold labelEffect
  simp_rw [hc]
  rw [Finset.sum_smul]

/-- The normalized trace of the successful raw effects averages to the
exact success probability. This is the scalar `x` in ConverseXIV.Branch. -/
theorem raw_trace_average (p : Z → ℝ)
    (V : Z → Matrix R (Fin d) ℂ) (label : Z → R → Option I)
    (A : I → Matrix (Fin d) (Fin d) ℂ) (q : ℝ) (hd : 0 < d)
    (hA : ∑ i, A i = 1)
    (h : ∀ i, ∑ z, p z • labelEffect (V z) (label z) i = q • A i) :
    ∑ z, p z * ((∑ i, labelEffect (V z) (label z) i).trace.re / (d : ℝ)) = q := by
  have ht : (∑ z, p z • ∑ i, labelEffect (V z) (label z) i) =
      q • (1 : Matrix (Fin d) (Fin d) ℂ) := by
    simp_rw [Finset.smul_sum]
    rw [sum_comm]
    simp_rw [h]
    rw [← Finset.smul_sum, hA]
  have hh := congrArg (fun M : Matrix (Fin d) (Fin d) ℂ => M.trace.re) ht
  simp only [Matrix.trace_sum, Matrix.trace_smul, Complex.re_sum, Complex.smul_re,
    smul_eq_mul, Matrix.trace_one, Fintype.card_fin, Complex.natCast_re] at hh
  have hd' : (d : ℝ) ≠ 0 := (Nat.cast_pos.mpr hd).ne'
  calc
    _ = (∑ z, p z * (∑ i, (labelEffect (V z) (label z) i).trace.re)) / d := by
      simp only [Matrix.trace_sum, Complex.re_sum, div_eq_mul_inv, ← mul_assoc, ← sum_mul]
    _ = _ := by rw [hh]; field_simp

/-- Label weights are nonnegative real numbers; only labels actually
represented by a raw row can have nonzero weights. The residual matrix
rank is thus tied to the real coefficient support, not an assumed row cap. -/
theorem weighted_label_budget (V : Matrix R (Fin d) ℂ) (label : R → Option I)
    (A : I → Matrix (Fin d) (Fin d) ℂ) (hA : ∀ i, A i ≠ 0)
    (w : I → ℝ)
    (hw : ∀ i, labelEffect V label i = w i • A i)
    (hV : Vᴴ * V = 1) :
    (univ.filter fun i => w i ≠ 0).card +
      (1 - ∑ i, w i • A i).rank ≤ Fintype.card R := by
  classical
  have hb := raw_budget V label (univ.filter fun i => w i ≠ 0) (fun i hi => by
    have hi' : w i ≠ 0 := (mem_filter.mp hi).2
    by_contra! hn
    have hzero : labelEffect V label i = 0 := by simp [labelEffect, hn]
    rw [hw i] at hzero
    exact (smul_ne_zero hi' (hA i)) hzero)
  have ht := raw_total V label
  rw [hV] at ht
  simp_rw [hw] at ht
  rw [← eq_sub_of_add_eq' ht]
  exact hb


/-- The same filtered readout effect is positive semidefinite. -/
theorem filtered_psd (V : Matrix R (Fin d) ℂ) (P : R → Prop) [DecidablePred P] :
    (∑ r, if P r then rowEffect V r else 0).PosSemidef := by
  classical
  let M : Matrix {r : R // P r} (Fin d) ℂ := fun r i => V r i
  have h : Mᴴ * M = ∑ r, if P r then rowEffect V r else 0 := by
    ext i j
    have hit (r : R) :
        (if P r then rowEffect V r else 0) i j =
          if P r then star (V r i) * V r j else 0 := by
      by_cases hr : P r <;> simp [hr, rowEffect, outer, vecMulVec_apply]
    simp only [Matrix.mul_apply, conjTranspose_apply, M, Matrix.sum_apply, hit,
      ← Finset.sum_filter, ← Finset.sum_subtype_eq_sum_filter, Finset.subtype_univ]
  rw [← h]
  exact Matrix.posSemidef_conjTranspose_mul_self M

end
end NCV.ReadoutConverseBridge

#print axioms NCV.ReadoutConverseBridge.filtered_rank_le
#print axioms NCV.ReadoutConverseBridge.raw_budget
#print axioms NCV.ReadoutConverseBridge.raw_total
#print axioms NCV.ReadoutConverseBridge.weighted_raw_parallel
#print axioms NCV.ReadoutConverseBridge.weighted_label_budget

#print axioms NCV.ReadoutConverseBridge.outer_smul
#print axioms NCV.ReadoutConverseBridge.outer_ne_zero
#print axioms NCV.ReadoutConverseBridge.weighted_raw_weights
#print axioms NCV.ReadoutConverseBridge.raw_trace_average

#print axioms NCV.ReadoutConverseBridge.filtered_psd
