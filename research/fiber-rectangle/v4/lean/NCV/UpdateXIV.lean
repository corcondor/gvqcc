import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace

/-! # Rank-one update of the upper spectral barrier

A direct right-inverse certificate gives the exact trace increment. The
certificate is a positive definite matrix plus a positive semidefinite one,
so the updated gap itself is positive definite.
-/

namespace NCV.UpdateXIV

open Matrix
open scoped ComplexOrder Matrix

variable {d : ℕ}

private theorem outer_psd (v : Fin d → ℂ) : (vecMulVec v (star v)).PosSemidef := by
  rw [vecMulVec_eq (Fin 1), ← conjTranspose_replicateCol]
  exact posSemidef_self_mul_conjTranspose _

private theorem smul_psd {A : Matrix (Fin d) (Fin d) ℂ} (hA : A.PosSemidef)
    {c : ℝ} (hc : 0 ≤ c) : (c • A).PosSemidef := by
  refine ⟨?_, fun x => ?_⟩
  · rw [IsHermitian, conjTranspose_smul, star_trivial, hA.isHermitian.eq]
  · rw [smul_mulVec_assoc, dotProduct_smul, Complex.real_smul]
    exact mul_nonneg (Complex.zero_le_real.mpr hc) (hA.2 x)

/-- Compressing a Hermitian matrix between two copies of an outer product. -/
private theorem compress {H : Matrix (Fin d) (Fin d) ℂ} (hH : H.IsHermitian)
    (v : Fin d → ℂ) :
    let A := vecMulVec v (star v)
    A * H * A = (trace (H * A)).re • A := by
  intro A
  have hA : A.IsHermitian := (outer_psd v).isHermitian
  have hre : ((trace (H * A)).re : ℂ) = trace (H * A) := by
    rw [← Complex.conj_eq_iff_re, ← Complex.star_def, ← trace_conjTranspose,
      conjTranspose_mul, hH.eq, hA.eq, trace_mul_comm]
  have hm (i j : Fin d) : (H * A) i j = (H *ᵥ v) i * star v j := by
    simp only [mul_apply, A, vecMulVec_apply, mulVec, dotProduct, Finset.sum_mul, mul_assoc]
  rw [Matrix.mul_assoc]
  ext i j : 1
  rw [Matrix.smul_apply, Complex.real_smul, hre, mul_apply, trace, Finset.sum_mul]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [diag_apply, hm, hm]
  simp only [A, vecMulVec_apply]
  ac_rfl

/-- Sherman–Morrison step for the gap, including preservation of strict positivity. -/
theorem rankOneStep {d : ℕ} [NeZero d] {G : Matrix (Fin d) (Fin d) ℂ}
    (hG : G.PosDef) (v : Fin d → ℂ) {t : ℝ} (ht : 0 < t)
    (hb : (trace (G⁻¹ * vecMulVec v (star v))).re * t < 1) :
    (G - t • vecMulVec v (star v)).PosDef ∧
    (trace ((G - t • vecMulVec v (star v))⁻¹)).re = (trace (G⁻¹)).re +
      t * (trace (G⁻¹ * G⁻¹ * vecMulVec v (star v))).re /
        (1 - t * (trace (G⁻¹ * vecMulVec v (star v))).re) := by
  let H := G⁻¹
  let A := vecMulVec v (star v)
  let b := (trace (H * A)).re
  let c := t / (1 - t * b)
  have hd : 0 < 1 - t * b := sub_pos.mpr ((mul_comm t b).trans_lt hb)
  have hH : H.PosDef := hG.inv
  have hGH : G * H = 1 := mul_nonsing_inv _ hG.det_pos.ne'.isUnit
  have hAH : A * H * A = b • A := compress hH.isHermitian v
  have h₁ : (G - t • A) * H = 1 - t • (A * H) := by
    rw [Matrix.sub_mul, hGH, Matrix.smul_mul]
  have h₂ : (G - t • A) * (H * A * H) = (1 - t * b) • (A * H) := by
    rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, h₁, Matrix.sub_mul, Matrix.one_mul,
      Matrix.smul_mul, hAH, Matrix.sub_mul, Matrix.smul_mul, Matrix.smul_mul,
      smul_smul, sub_smul, one_smul]
  have hi : (G - t • A)⁻¹ = H + c • (H * A * H) := by
    apply inv_eq_right_inv
    rw [Matrix.mul_add, Matrix.mul_smul, h₁, h₂, smul_smul,
      show c * (1 - t * b) = t from div_mul_cancel₀ _ hd.ne', sub_add_cancel]
  constructor
  · apply posDef_inv_iff.mp
    rw [hi]
    have hpsd := (outer_psd v).mul_mul_conjTranspose_same H
    rw [hH.isHermitian.eq] at hpsd
    exact hH.add_posSemidef (smul_psd hpsd (div_pos ht hd).le)
  · rw [hi, trace_add, trace_smul, trace_mul_cycle H A H, Complex.add_re,
      Complex.smul_re, smul_eq_mul, show c = t / (1 - t * b) from rfl, div_mul_eq_mul_div]

end NCV.UpdateXIV
