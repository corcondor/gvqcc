import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic.FieldSimp

/-! # Saturating each success operator and tilting the finite branch law -/

namespace NCV.TiltXIV
open Matrix Finset
open scoped ComplexOrder

variable {d n : ℕ}

private theorem omitZero (U : Matrix (Fin d) (Fin d) ℂ) (f : Fin d → ℝ)
    (hf : ∀ i, 0 ≤ f i) (j : Fin d) (hj : f j = 0) :
    ∃ V : Matrix (Fin d) (Fin (d - 1)) ℂ,
      V * Vᴴ = U * diagonal (fun i => (f i : ℂ)) * Uᴴ := by
  let s := univ.erase j
  have hs : Fintype.card s = d - 1 := by simp [s, card_erase_of_mem]
  let e := (Fintype.equivFinOfCardEq hs).symm
  let V : Matrix (Fin d) (Fin (d - 1)) ℂ := of fun i k =>
    U i (e k) * (Real.sqrt (f (e k)) : ℂ)
  refine ⟨V, ?_⟩
  ext i l : 1
  let g (k : Fin d) := U i k * (f k : ℂ) * star (U l k)
  have hg : g j = 0 := by simp [g, hj]
  rw [mul_apply, mul_apply]
  simp only [mul_diagonal, conjTranspose_apply]
  change _ = ∑ k, g k
  calc
    _ = ∑ k, g (e k) := by
      refine sum_congr rfl fun k _ => ?_
      simp only [V, of_apply, StarMul.star_mul, g]
      simp only [Complex.star_def, Complex.conj_ofReal]
      rw [← mul_assoc, mul_assoc (U i _), ← Complex.ofReal_mul, Real.mul_self_sqrt (hf _)]
    _ = ∑ k ∈ s, g k := (e.sum_comp (fun k : s => g k)).trans (sum_coe_sort s g)
    _ = _ := by simpa only [hg, add_zero] using sum_erase_add _ g (mem_univ j)

/-- At a maximal eigenvalue, the rescaled failure operator has a factor with
only `d - 1` columns, even if several eigenvalues are maximal. -/
theorem saturate [NeZero d] {X : Matrix (Fin d) (Fin d) ℂ}
    (hX : X.PosSemidef) (hI : (1 - X).PosSemidef) (hn : X ≠ 0) :
    ∃ j : Fin d, let r := hX.1.eigenvalues j
      (∀ i, hX.1.eigenvalues i ≤ r) ∧ 0 < r ∧ r ≤ 1 ∧
      (1 - (1 / r) • X).PosSemidef ∧ (1 - (1 / r) • X).rank ≤ d - 1 ∧
      ∃ v : Fin (d - 1) → Fin d → ℂ,
        ∑ i, vecMulVec (v i) (star (v i)) = 1 - (1 / r) • X := by
  let g := hX.1.eigenvalues
  let U : Matrix (Fin d) (Fin d) ℂ := hX.1.eigenvectorUnitary
  have hU : Uᴴ * U = 1 := hX.1.eigenvectorUnitary.2.1
  have hU' : U * Uᴴ = 1 := hX.1.eigenvectorUnitary.2.2
  have he : X = U * diagonal (fun i => (g i : ℂ)) * Uᴴ := hX.1.spectral_theorem
  obtain ⟨j, _, hj⟩ := exists_max_image univ g univ_nonempty
  let r := g j
  have hmax : ∀ i, g i ≤ r := fun i => hj i (mem_univ i)
  have hr : 0 < r := by
    by_contra! h
    have hz : ∀ i, g i = 0 := fun i => le_antisymm ((hmax i).trans h) (hX.eigenvalues_nonneg i)
    apply hn
    simpa [hz] using he
  have hle : r ≤ 1 := by
    have hD := hI.conjTranspose_mul_mul_same U
    rw [he, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, hU, ← Matrix.mul_assoc,
      ← Matrix.mul_assoc, hU, Matrix.one_mul, Matrix.mul_assoc, hU, Matrix.mul_one,
      ← diagonal_one, diagonal_sub] at hD
    have h := posSemidef_diagonal_iff.mp hD j
    exact sub_nonneg.mp (by simpa using (Complex.nonneg_iff.mp h).1 : 0 ≤ 1 - g j)
  let f := fun i => 1 - (1 / r) * g i
  have hf (i) : 0 ≤ f i := by
    rw [show f i = 1 - 1 / r * g i from rfl, div_mul_eq_mul_div, one_mul]
    exact sub_nonneg.mpr ((div_le_one hr).mpr (hmax i))
  have hj0 : f j = 0 := sub_eq_zero.mpr (div_mul_cancel₀ _ hr.ne').symm
  have he' : 1 - (1 / r) • X = U * diagonal (fun i => (f i : ℂ)) * Uᴴ := by
    have hdiag : (fun i => (f i : ℂ)) = fun i => (1 : ℂ) - ((1 / r : ℝ) • fun i => (g i : ℂ)) i := by
      funext i
      simp only [f, Pi.smul_apply, Complex.real_smul, Complex.ofReal_sub, Complex.ofReal_one,
        Complex.ofReal_mul]
    rw [hdiag, ← diagonal_sub, diagonal_one, diagonal_smul, Matrix.mul_sub, Matrix.mul_one,
      Matrix.mul_smul, Matrix.sub_mul, hU', Matrix.smul_mul, ← he]
  obtain ⟨V, hV⟩ := omitZero U f hf j hj0
  refine ⟨j, hmax, hr, hle, ?_⟩
  change (1 - (1 / r) • X).PosSemidef ∧ _
  rw [he', ← hV]
  refine ⟨posSemidef_self_mul_conjTranspose _, ?_, fun j i => V i j, ?_⟩
  · simpa using (rank_mul_le_left V Vᴴ).trans (rank_le_card_width V)
  · ext i k : 1
    simp only [Matrix.sum_apply, vecMulVec_apply, Pi.star_apply, mul_apply, conjTranspose_apply]

/-- Scaling all the nonnegative weights on a branch rescales its operator. -/
theorem rescale (A : Fin n → Matrix (Fin d) (Fin d) ℂ) (w : Fin n → ℝ) (r : ℝ) :
    (∑ i, (w i / r) • A i) = (1 / r) • ∑ i, w i • A i := by
  rw [Finset.smul_sum]
  simp only [smul_smul, div_mul_eq_mul_div, one_mul]

/-- Size bias by the top eigenvalue cancels the new branch denominator.
The normalization constant is at most one, so each mean weakly increases. -/
theorem tilt {Ω : Type*} [Fintype Ω] [NeZero n] (p r : Ω → ℝ) (w : Ω → Fin n → ℝ)
    {q : ℝ} (hp : ∀ z, 0 ≤ p z) (hp1 : ∑ z, p z = 1)
    (hr : ∀ z, 0 < r z) (hr1 : ∀ z, r z ≤ 1) (hw : ∀ z i, 0 ≤ w z i)
    (hq : ∀ i, ∑ z, p z * w z i = q) :
    let Z := ∑ z, p z * r z
    let p' := fun z => p z * r z / Z
    let w' := fun z i => w z i / r z
    0 < Z ∧ Z ≤ 1 ∧ (∀ z, 0 ≤ p' z) ∧ (∑ z, p' z) = 1 ∧
    (∀ z i, 0 ≤ w' z i) ∧ (∀ i, ∑ z, p' z * w' z i = q / Z) ∧ q ≤ q / Z := by
  intro Z p' w'
  have hZ : 0 < Z := by
    obtain ⟨z, hz, hzp⟩ := exists_ne_zero_of_sum_ne_zero (hp1.trans_ne one_ne_zero)
    exact sum_pos' (fun y _ => mul_nonneg (hp y) (hr y).le)
      ⟨z, hz, mul_pos (lt_of_le_of_ne (hp z) hzp.symm) (hr z)⟩
  have hZ1 : Z ≤ 1 := by
    exact (sum_le_sum (fun z _ => mul_le_of_le_one_right (hp z) (hr1 z))).trans_eq hp1
  have hq0 : 0 ≤ q := (sum_nonneg fun z _ => mul_nonneg (hp z) (hw z 0)).trans_eq (hq 0)
  refine ⟨hZ, hZ1, fun z => div_nonneg (mul_nonneg (hp z) (hr z).le) hZ.le, ?_,
    fun z i => div_nonneg (hw z i) (hr z).le, ?_, ?_⟩
  · simp only [p', ← sum_div]
    exact div_self hZ.ne'
  · intro i
    rw [← hq i, sum_div]
    refine sum_congr rfl fun z _ => ?_
    dsimp [p', w']
    have hz := (hr z).ne'
    field_simp
    ac_rfl
  · exact (le_div_iff₀ hZ).mpr (mul_le_of_le_one_right hq0 hZ1)

end NCV.TiltXIV
