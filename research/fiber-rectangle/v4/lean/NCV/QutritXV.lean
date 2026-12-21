import NCV.CertificateXV
import NCV.RowXV
import NCV.GramXV

/-!
# A nine-ray counterexample to the qutrit Hesse value

This imports the same `attainable` set as Part XIV. In particular we have
not restricted the branches to a predetermined number of successes.
-/

namespace NCV.QutritXV
open Matrix Finset NCV.OptimalXIV NCV.RayXV
open scoped ComplexOrder Matrix

variable {z : ℂ}

noncomputable def target (hz : z^2 + z + 1 = 0) (hs : star z = z^2) : Target 3 where
  n := 9
  pos := by decide
  A i := (1 / 231 : ℝ) • vecMulVec (ray z i) (star (ray z i))
  psd i := by
    have h : (vecMulVec (ray z i) (star (ray z i))).PosSemidef := by
      rw [vecMulVec_eq (Fin 1), ← conjTranspose_replicateCol]
      exact posSemidef_self_mul_conjTranspose _
    refine ⟨?_, fun x => ?_⟩
    · rw [IsHermitian, conjTranspose_smul, star_trivial, h.isHermitian.eq]
    · rw [smul_mulVec_assoc, dotProduct_smul, Complex.real_smul]
      exact mul_nonneg (Complex.zero_le_real.mpr (by norm_num)) (h.2 x)
  total := by
    rw [← Finset.smul_sum, ray_total hz hs, smul_smul]
    norm_num

/-- Pointwise upper bound: a qutrit POVM for which every one-qubit
simulation has success at most 3/4. -/
theorem upper (hz : z^2 + z + 1 = 0) (hs : star z = z^2) {q : ℝ}
    (hq : q ∈ attainable (target hz hs)) : q ≤ 3/4 := by
  refine RowXV.reduce (target hz hs) (ray z) (ray_ne hz hs) (fun _ => rfl) (ray_trace hz hs) ?_ hq
  intro w hw hcard hA heq
  have hsmall : (Finset.univ.filter (fun i => w i ≠ 0)).card ≤ 5 := by
    by_contra! h
    have hfull := weights_ne hz hs w (heq (by omega))
    have eh : (Finset.univ.filter (fun i => w i ≠ 0)) = Finset.univ := by
      ext i
      exact Finset.mem_filter.trans (and_iff_left (hfull i))
    rw [eh, Finset.card_univ, Fintype.card_fin] at hcard
    exact (by decide : ¬ (9 : ℕ) ≤ 6) hcard
  let P := fun c : Fin 3 → Fin 3 → ℂ => 0 < ∑ b, ∑ j, Complex.normSq (c b j)
  let B := fun (c : Fin 3 → Fin 3 → ℂ) (i : Fin 9) =>
    308 * (∑ b, ∑ j, Complex.normSq (c b j)) ≤
    9 * ∑ b, Complex.normSq (∑ j, star (c b j) * ray z i j)
  obtain ⟨c,hc,hd⟩ := GramXV.cover P B w hsmall (CertificateXV.complex_cover hz hs)
  exact GramXV.bound (ray z) w hw hA c hc hd

/-- The infimum defining Q₂(3); no probabilistic or asymptotic assumptions. -/
theorem worst : Q 2 ≤ 3/4 := by
  obtain ⟨z,hz,hs⟩ := exists_z
  have hb : BddBelow (Set.range fun T : Target 3 => sSup (attainable T)) := by
    refine ⟨0, ?_⟩
    rintro _ ⟨T,rfl⟩
    exact Real.sSup_nonneg (fun _ ha => ha.1.1)
  exact (ciInf_le hb (target hz hs)).trans
    (csSup_le ⟨_,quarter_mem _⟩ (fun _ h => upper hz hs h))

/-- Strict refutation of the proposed equality Q₂(3) = (4 - √3)/3. -/
theorem below_hesse_value : Q 2 < (4 - Real.sqrt 3)/3 := by
  refine worst.trans_lt ?_
  have h := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  nlinarith [Real.sqrt_nonneg 3]

end NCV.QutritXV
