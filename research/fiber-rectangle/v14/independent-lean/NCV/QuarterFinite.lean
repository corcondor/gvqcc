import Mathlib.Data.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Lean.Elab.Tactic.Omega

/-!
# Finite branch normalization and one-row saving (Part XIV supplement)

These results implement the new finite-dimension correction to quarter.tex.
The probability identities are for arbitrary finite branch sets (not merely
independent outcomes), including null branches. The residual-rank reduction
is an actual matrix theorem. This file does not establish the random-frame
asymptotic converse or a general quantum instrument implementation.
-/

namespace NCV.QuarterFinite

open Finset Matrix
open scoped Matrix ComplexOrder
noncomputable section

variable {B I : Type*} [Fintype B] [Fintype I]

def normalizer (p r : B → ℝ) : ℝ := ∑ b, p b * r b

def normalizedProb (p r : B → ℝ) (b : B) : ℝ :=
  p b * r b / normalizer p r

def normalizedWeight (w : B → I → ℝ) (r : B → ℝ) (b : B) (i : I) : ℝ :=
  w b i / r b

/-- The probability of a branch is multiplied by its scale, and then divided
by the mean scale. -/
theorem prob_sum (p r : B → ℝ) (hZ : normalizer p r ≠ 0) :
    ∑ b, normalizedProb p r b = 1 := by
  simp only [normalizedProb, div_eq_mul_inv, ← Finset.sum_mul]
  exact mul_inv_cancel₀ hZ

theorem prob_nonneg (p r : B → ℝ) (hp : ∀ b, 0 ≤ p b)
    (hr : ∀ b, 0 ≤ r b) (b : B) :
    0 ≤ normalizedProb p r b := by
  unfold normalizedProb
  exact div_nonneg (mul_nonneg (hp b) (hr b))
    (Finset.sum_nonneg fun j _ => mul_nonneg (hp j) (hr j))

theorem mean_scale_le_one (p r : B → ℝ) (hp : ∀ b, 0 ≤ p b)
    (hsum : ∑ b, p b = 1) (hr : ∀ b, r b ≤ 1) :
    normalizer p r ≤ 1 := by
  calc
    normalizer p r ≤ ∑ b, p b * 1 := by
      exact Finset.sum_le_sum fun b _ => mul_le_mul_of_nonneg_left (hr b) (hp b)
    _ = 1 := by simpa using hsum

/-- A scalar test, such as a normalized trace or a fixed unit-vector
quadratic form, proves the normalizer cannot fall below the old success.
The `a` are the individual effects' values under that test. -/
theorem mean_scale_ge_success (p r : B → ℝ) (w : B → I → ℝ) (a : I → ℝ)
    (c : ℝ) (hp : ∀ b, 0 ≤ p b) (ha : ∑ i, a i = 1)
    (hw : ∀ i, ∑ b, p b * w b i = c)
    (hx : ∀ b, (∑ i, a i * w b i) ≤ r b) :
    c ≤ normalizer p r := by
  calc
    c = ∑ i, a i * c := by rw [← Finset.sum_mul, ha, one_mul]
    _ = ∑ i, a i * (∑ b, p b * w b i) := by simp_rw [hw]
    _ = ∑ b, p b * (∑ i, a i * w b i) := by
      simp_rw [Finset.mul_sum]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro b _
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ ≤ normalizer p r :=
      Finset.sum_le_sum fun b _ => mul_le_mul_of_nonneg_left (hx b) (hp b)

/-- Exact equality for *every* label after reweighting.
A zero-scale branch may be discarded because its old coefficients vanish. -/
theorem normalized_average (p r : B → ℝ) (w : B → I → ℝ)
    (c : ℝ) (hZ : normalizer p r ≠ 0)
    (hzero : ∀ b i, r b = 0 → w b i = 0)
    (hw : ∀ i, ∑ b, p b * w b i = c) (i : I) :
    (∑ b, normalizedProb p r b * normalizedWeight w r b i) =
      c / normalizer p r := by
  calc
    _ = ∑ b, (p b * w b i) / normalizer p r := by
      apply Finset.sum_congr rfl
      intro b _
      unfold normalizedProb normalizedWeight
      by_cases hb : r b = 0
      · simp [hb, hzero b i hb]
      · field_simp [hb, hZ] <;> ring
    _ = (∑ b, p b * w b i) / normalizer p r := by
      simp only [div_eq_mul_inv, ← Finset.sum_mul]
    _ = _ := by rw [hw]

/-- Branch rescaling does not create new successful labels. -/
theorem support_containment [DecidableEq I] (w : B → I → ℝ) (r : B → ℝ)
    (b : B) :
    (Finset.univ.filter fun i => normalizedWeight w r b i ≠ 0) ⊆
      (Finset.univ.filter fun i => w b i ≠ 0) := by
  intro i hi
  simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hi ⊢
  intro hw
  apply hi
  simp [normalizedWeight, hw]

/-- Finite nonnegative law, with success at least the old guarantee.
All branches with positive normalized mass have positive scale. -/
theorem finite_reweight (p r : B → ℝ) (w : B → I → ℝ) (a : I → ℝ)
    (c : ℝ) (hc : 0 < c)
    (hp : ∀ b, 0 ≤ p b) (hsum : ∑ b, p b = 1)
    (hr : ∀ b, 0 ≤ r b) (hr1 : ∀ b, r b ≤ 1)
    (hn : ∀ b i, 0 ≤ w b i)
    (ha : ∑ i, a i = 1)
    (hzero : ∀ b i, r b = 0 → w b i = 0)
    (hw : ∀ i, ∑ b, p b * w b i = c)
    (hx : ∀ b, (∑ i, a i * w b i) ≤ r b) :
    let Z := normalizer p r
    c ≤ Z ∧ Z ≤ 1 ∧ c ≤ c / Z ∧ c / Z ≤ 1 ∧
    (∑ b, normalizedProb p r b = 1) ∧
    (∀ b, 0 ≤ normalizedProb p r b) ∧
    (∀ b i, 0 ≤ normalizedWeight w r b i) ∧
    (∀ b, 0 < normalizedProb p r b → 0 < r b) ∧
    (∀ i, ∑ b, normalizedProb p r b * normalizedWeight w r b i = c / Z) := by
  intro Z
  have hge : c ≤ Z := mean_scale_ge_success p r w a c hp ha hw hx
  have hle : Z ≤ 1 := mean_scale_le_one p r hp hsum hr1
  have hZ : 0 < Z := hc.trans_le hge
  refine ⟨hge, hle, (le_div_iff₀ hZ).mpr ?_, (div_le_iff₀ hZ).mpr ?_,
    prob_sum p r hZ.ne', prob_nonneg p r hp hr, ?_, ?_, ?_⟩
  · simpa only [mul_one] using mul_le_mul_of_nonneg_left hle hc.le
  · simpa only [one_mul] using hge
  · intro b i
    exact div_nonneg (hn b i) (hr b)
  · intro b hb
    by_contra! h
    have hz : r b = 0 := le_antisymm h (hr b)
    simp [normalizedProb, hz] at hb
  · intro i
    exact normalized_average p r w c hZ.ne' hzero hw i

/-! ## Matrix-level residual rank -/

/-- This is rank-nullity applied to the residual effect, with a genuine
nonzero kernel vector. -/
theorem rank_lt_of_kernel_vector {d : ℕ} (R : Matrix (Fin d) (Fin d) ℂ)
    (v : Fin d → ℂ) (hv : v ≠ 0) (hker : R *ᵥ v = 0) :
    R.rank < d := by
  have hk : LinearMap.ker R.mulVecLin ≠ ⊥ := by
    intro h
    have hvk : v ∈ LinearMap.ker R.mulVecLin :=
      LinearMap.mem_ker.mpr (by simpa only [Matrix.mulVecLin_apply] using hker)
    rw [h] at hvk
    exact hv ((Submodule.mem_bot ℂ).mp hvk)
  have hf : 1 ≤ Module.finrank ℂ (LinearMap.ker R.mulVecLin) :=
    Submodule.one_le_finrank_iff.mpr hk
  have hi := LinearMap.finrank_range_add_finrank_ker R.mulVecLin
  change R.rank + Module.finrank ℂ (LinearMap.ker R.mulVecLin) =
    Module.finrank ℂ (Fin d → ℂ) at hi
  rw [Module.finrank_fintype_fun_eq_card, Fintype.card_fin] at hi
  omega

/-- A branch rescaled by a nonzero eigenvalue has a singular residual.
This is the actual matrix rank saving, rather than a scalar row-count
assumption. The POVM application takes the largest eigenvalue as `t`. -/
theorem scaled_residual_rank {d : ℕ} (X : Matrix (Fin d) (Fin d) ℂ)
    (v : Fin d → ℂ) (hv : v ≠ 0) {t : ℝ} (ht : t ≠ 0)
    (heig : X *ᵥ v = t • v) :
    (1 - t⁻¹ • X).rank < d := by
  apply rank_lt_of_kernel_vector _ v hv
  rw [sub_mulVec, one_mulVec, smul_mulVec_assoc, heig, smul_smul,
    inv_mul_cancel₀ ht, one_smul, sub_self]

/-- The rank-saving condition follows directly from mathlib's Hermitian
spectral theorem whenever the selected eigenvalue is positive. -/
theorem hermitian_residual_rank {d : ℕ} {X : Matrix (Fin d) (Fin d) ℂ}
    (hX : X.IsHermitian) (j : Fin d) (ht : 0 < hX.eigenvalues j) :
    (1 - (hX.eigenvalues j)⁻¹ • X).rank < d := by
  apply scaled_residual_rank X (⇑(hX.eigenvectorBasis j))
  · exact hX.eigenvectorBasis.orthonormal.ne_zero j
  · exact ht.ne'
  · exact hX.mulVec_eigenvectorBasis j


/-- PSD is preserved by rescaling with an upper bound on all eigenvalues.
In particular the normalized branch remains a sub-POVM. -/
theorem hermitian_residual_psd {d : ℕ} {X : Matrix (Fin d) (Fin d) ℂ}
    (hX : X.IsHermitian) {t : ℝ} (ht : 0 < t)
    (hmax : ∀ i, hX.eigenvalues i ≤ t) :
    (1 - t⁻¹ • X).PosSemidef := by
  let U : Matrix (Fin d) (Fin d) ℂ := hX.eigenvectorUnitary
  let D := Matrix.diagonal (fun i => (hX.eigenvalues i : ℂ))
  let E := Matrix.diagonal (fun i => ((1 - t⁻¹ * hX.eigenvalues i : ℝ) : ℂ))
  have hXD : X = U * D * star U := hX.spectral_theorem
  have hE : E = 1 - t⁻¹ • D := by
    change Matrix.diagonal (fun i => ((1 - t⁻¹ * hX.eigenvalues i : ℝ) : ℂ)) =
      Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) -
        t⁻¹ • Matrix.diagonal (fun i => (hX.eigenvalues i : ℂ))
    rw [← Matrix.diagonal_smul, Matrix.diagonal_sub]
    congr 1
    funext i
    simp [Complex.ofReal_sub, Complex.ofReal_mul, RCLike.real_smul_eq_coe_smul,
      smul_eq_mul]
  have hEP : E.PosSemidef := by
    apply Matrix.PosSemidef.diagonal
    intro i
    change 0 ≤ ((1 - t⁻¹ * hX.eigenvalues i : ℝ) : ℂ)
    have hh : hX.eigenvalues i / t ≤ 1 := (div_le_iff₀ ht).mpr (by simpa using hmax i)
    rw [Complex.nonneg_iff]
    simp only [Complex.ofReal_re, Complex.ofReal_im, and_true]
    rw [inv_mul_eq_div]
    exact sub_nonneg.mpr hh
  have hC := hEP.mul_mul_conjTranspose_same U
  have hm : U * star U = 1 := unitary.coe_mul_star_self hX.eigenvectorUnitary
  have hcalc : U * E * star U = 1 - t⁻¹ • X := by
    rw [hE, mul_sub, sub_mul, mul_one, Matrix.mul_smul, Matrix.smul_mul,
      ← hXD, hm]
  rw [Matrix.star_eq_conjTranspose] at hcalc
  rw [← hcalc]
  exact hC

/-- The largest positive eigenvalue exists for a nonzero PSD matrix; choosing
it simultaneously guarantees PSD of the new residual and drops its rank. -/
theorem nonzero_psd_saturation {d : ℕ} {X : Matrix (Fin d) (Fin d) ℂ}
    (hX : X.PosSemidef) (hn : X ≠ 0) :
    ∃ t : ℝ, 0 < t ∧ (1 - t⁻¹ • X).PosSemidef ∧ (1 - t⁻¹ • X).rank < d := by
  classical
  have hne : hX.1.eigenvalues ≠ 0 := by
    intro h
    have hh := hX.1.spectral_theorem
    rw [h, Pi.comp_zero, RCLike.ofReal_zero,
      (by rfl : Function.const (Fin d) (0 : ℂ) = fun _ ↦ 0),
      diagonal_zero, mul_zero, zero_mul] at hh
    exact hn hh
  obtain ⟨i, hi⟩ := Function.ne_iff.mp hne
  have hi' : 0 < hX.1.eigenvalues i :=
    lt_of_le_of_ne (hX.eigenvalues_nonneg i) (Ne.symm hi)
  letI : Nonempty (Fin d) := ⟨i⟩
  obtain ⟨j, _, hj⟩ := Finset.exists_max_image Finset.univ hX.1.eigenvalues
    Finset.univ_nonempty
  have ht : 0 < hX.1.eigenvalues j := hi'.trans_le (hj i (Finset.mem_univ i))
  exact ⟨_, ht, hermitian_residual_psd hX.1 ht (fun k => hj k (Finset.mem_univ k)),
    hermitian_residual_rank hX.1 j ht⟩

/-- Once a nonzero residual has lost at least one rank, the available number
of successful rows rises from `(k-1)*d` to `(k-1)*d+1`. -/
theorem row_budget {k d m r : ℕ} (hk : 1 ≤ k) (hd : 0 < d)
    (hm : m ≤ (k - 1) * d + 1) (hr : r < d) :
    m + r ≤ k * d := by
  have hk' : k - 1 + 1 = k := Nat.sub_add_cancel hk
  have h := congrArg (fun x : ℕ => x * d) hk'
  change (k - 1 + 1) * d = k * d at h
  rw [Nat.add_mul, one_mul] at h
  omega


/-! ## Rank-one Sherman--Morrison matrix identity -/

/-- A complete finite matrix inverse-update identity under the exact
rank-one compression relation.  The noncommutative matrix multiplication
is retained; the only scalar simplification is `1 - t*b`. -/
theorem rank_one_update_product {d : ℕ}
    (G H A : Matrix (Fin d) (Fin d) ℂ) {t b : ℝ}
    (hGH : G * H = 1) (hA : A * H * A = b • A)
    (ht : 1 - t * b ≠ 0) :
    (G - t • A) * (H + (t / (1 - t * b)) • (H * A * H)) = 1 := by
  let c := t / (1 - t * b)
  have h1 : G * (H * A * H) = A * H := by
    rw [← mul_assoc, ← mul_assoc, hGH, one_mul]
  have h2 : A * (H * A * H) = b • (A * H) := by
    rw [← mul_assoc, ← mul_assoc, hA, Matrix.smul_mul]
  have hc : c - (t + t * (c * b)) = 0 := by
    dsimp [c]
    field_simp [ht]
    ring
  change (G - t • A) * (H + c • (H * A * H)) = 1
  calc
    _ = 1 + c • (A * H) - (t • (A * H) + (t * (c * b)) • (A * H)) := by
      simp only [sub_mul, mul_add, Matrix.mul_smul, Matrix.smul_mul, hGH, h1, h2, smul_smul]
      rw [show c * (t * b) = t * (c * b) by ring]
      abel
    _ = 1 + (c - (t + t * (c * b))) • (A * H) := by
      rw [sub_smul, add_smul, add_sub_assoc]
    _ = 1 := by rw [hc, zero_smul, add_zero]

/-- Trace is linear in precisely the scalar coefficient used in the update. -/
theorem trace_update {d : ℕ} (H A : Matrix (Fin d) (Fin d) ℂ) (c : ℝ) :
    (H + c • (H * A * H)).trace.re =
      H.trace.re + c * (H * A * H).trace.re := by
  simp only [Matrix.trace_add, Matrix.trace_smul, Complex.add_re, Complex.smul_re, smul_eq_mul]


end
end NCV.QuarterFinite

#print axioms NCV.QuarterFinite.prob_sum
#print axioms NCV.QuarterFinite.mean_scale_ge_success
#print axioms NCV.QuarterFinite.normalized_average
#print axioms NCV.QuarterFinite.support_containment
#print axioms NCV.QuarterFinite.finite_reweight
#print axioms NCV.QuarterFinite.rank_lt_of_kernel_vector
#print axioms NCV.QuarterFinite.scaled_residual_rank
#print axioms NCV.QuarterFinite.hermitian_residual_rank
#print axioms NCV.QuarterFinite.row_budget

#print axioms NCV.QuarterFinite.hermitian_residual_psd
#print axioms NCV.QuarterFinite.nonzero_psd_saturation

#print axioms NCV.QuarterFinite.rank_one_update_product
#print axioms NCV.QuarterFinite.trace_update
