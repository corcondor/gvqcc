import NCV.BarrierXIII
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace

/-! Spectral gaps and the two frame trace identities for the upper barrier. -/

namespace NCV.SpectralXIV
open Matrix NCV.BarrierXIII
open scoped ComplexOrder
noncomputable section

variable {d : ℕ}

/-- A real diagonal in a fixed orthonormal basis. -/
private def inBasis (U : Matrix (Fin d) (Fin d) ℂ) (f : Fin d → ℝ) :=
  U * diagonal (fun j => (f j : ℂ)) * star U

private lemma inBasis_mul {U : Matrix (Fin d) (Fin d) ℂ} (hU : star U * U = 1)
    (f g : Fin d → ℝ) :
    inBasis U f * inBasis U g = inBasis U (fun j => f j * g j) := by
  simp only [inBasis, ← Matrix.mul_assoc, Complex.ofReal_mul]
  rw [Matrix.mul_assoc _ (star U) U, hU, Matrix.mul_one,
    Matrix.mul_assoc U, diagonal_mul_diagonal]

private lemma inBasis_inv {U : Matrix (Fin d) (Fin d) ℂ} (hU : star U * U = 1)
    (hU' : U * star U = 1) {f : Fin d → ℝ} (hf : ∀ j, 0 < f j) :
    (inBasis U f)⁻¹ = inBasis U (fun j => 1 / f j) := by
  apply Matrix.inv_eq_right_inv
  rw [inBasis_mul hU]
  simp only [one_div, mul_inv_cancel₀ (hf _).ne', inBasis, Complex.ofReal_one,
    diagonal_one, Matrix.mul_one, hU']

private lemma inBasis_trace {U : Matrix (Fin d) (Fin d) ℂ} (hU : star U * U = 1)
    (f : Fin d → ℝ) : (trace (inBasis U f)).re = ∑ j, f j := by
  rw [inBasis, trace_mul_cycle, hU, Matrix.one_mul, trace_diagonal, Complex.re_sum]
  rfl

/-- One eigenbasis computes both inverse traces and the shifted squared inverse trace. -/
theorem gaps {d : ℕ} [NeZero d] {G : Matrix (Fin d) (Fin d) ℂ} (hG : G.PosDef) :
    ∃ g : Fin d → ℝ, (∀ j, 0 < g j) ∧ (trace G⁻¹).re = potential g ∧
      (trace (G + 1)⁻¹).re = shifted g 1 ∧
      (trace ((G + 1)⁻¹ * (G + 1)⁻¹)).re = squareSum g 1 := by
  let g := hG.1.eigenvalues
  let U : Matrix (Fin d) (Fin d) ℂ := hG.1.eigenvectorUnitary
  have hU : star U * U = 1 := hG.1.eigenvectorUnitary.2.1
  have hU' : U * star U = 1 := hG.1.eigenvectorUnitary.2.2
  have hg : ∀ j, 0 < g j := hG.eigenvalues_pos
  have he : G = inBasis U g := hG.1.spectral_theorem
  have he' : G + 1 = inBasis U (fun j => g j + 1) := by
    simp only [inBasis, Complex.ofReal_add, Complex.ofReal_one, ← diagonal_add,
      diagonal_one, Matrix.mul_add, Matrix.mul_one, Matrix.add_mul, hU']
    exact congrArg (· + 1) he
  have hg' : ∀ j, 0 < g j + 1 := fun j => add_pos (hg j) one_pos
  refine ⟨g, hg, ?_, ?_, ?_⟩
  · rw [he, inBasis_inv hU hU' hg, inBasis_trace hU, potential]
  · rw [he', inBasis_inv hU hU' hg', inBasis_trace hU, shifted]
  · rw [he', inBasis_inv hU hU' hg', inBasis_mul hU, inBasis_trace hU, squareSum]
    simp only [← sq, one_div, inv_pow]

private lemma score_pos {M : Matrix (Fin d) (Fin d) ℂ} (hM : M.PosDef)
    {x : Fin d → ℂ} (hx : x ≠ 0) : 0 < (trace (M * vecMulVec x (star x))).re := by
  have hcol : M * replicateCol Unit x = replicateCol Unit (M *ᵥ x) := rfl
  rw [vecMulVec_eq Unit, ← Matrix.mul_assoc, hcol, trace_replicateCol_mul_replicateRow,
    dotProduct_comm]
  exact hM.re_dotProduct_pos hx

/-- The two score lists are strictly positive and sum to the corresponding traces. -/
theorem scoreData {d n : ℕ} [NeZero d] [NeZero n] {G : Matrix (Fin d) (Fin d) ℂ}
    (hG : G.PosDef) (v : Fin n → Fin d → ℂ) (hv : ∀ i, v i ≠ 0)
    (hs : ∑ i, vecMulVec (v i) (star (v i)) = 1) :
    let A := fun i => vecMulVec (v i) (star (v i))
    let b := fun i => (trace (G⁻¹ * A i)).re
    let c := fun i => (trace (G⁻¹ * G⁻¹ * A i)).re
    (∀ i, 0 < b i) ∧ (∀ i, 0 < c i) ∧ (∑ i, b i) = (trace G⁻¹).re ∧
      (∑ i, c i) = (trace (G⁻¹ * G⁻¹)).re := by
  intro A b c
  have hsq : (G⁻¹ * G⁻¹).PosDef := by
    have hI : (1 : Matrix (Fin d) (Fin d) ℂ).PosDef := PosDef.one
    simpa only [Matrix.mul_one, hG.inv.isHermitian.eq] using
      hI.conjTranspose_mul_mul_same (mulVec_injective_of_isUnit hG.inv.isUnit)
  have total (M : Matrix (Fin d) (Fin d) ℂ) :
      (∑ i, (trace (M * A i)).re) = (trace M).re := by
    rw [← Complex.re_sum, ← trace_sum, ← Matrix.mul_sum, show ∑ i, A i = 1 from hs,
      Matrix.mul_one]
  exact ⟨fun i => score_pos hG.inv (hv i), fun i => score_pos hsq (hv i),
    total _, total _⟩

end
end NCV.SpectralXIV
