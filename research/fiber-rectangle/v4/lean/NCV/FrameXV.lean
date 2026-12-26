import NCV.ReductionXV

/-!
# Reducing the asymptotic converse to two geometric properties of frames

The two remaining hypotheses below refer only to eigenvalue tests and
matrix ranks of a tight frame. They do not quantify over simulation
protocols, random seeds, exact success probabilities or their optima.
Existence in large dimension still relies on the mathematical proof.
-/
namespace NCV.FrameXV
open Matrix Finset NCV.OptimalXIV Filter Topology
open scoped ComplexOrder Matrix
noncomputable section

variable {d : ℕ}

def support {n : ℕ} (w : Fin n → ℝ) : ℕ := (univ.filter fun i => w i ≠ 0).card

def op (T : Target d) (w : Fin T.n → ℝ) := ∑ i, w i • T.A i

def mass (T : Target d) (w : Fin T.n → ℝ) : ℝ := (∑ i, w i) / T.n

/-- The codimension restriction and a homogeneous sparse Rayleigh bound. -/
structure Frame (T : Target d) (η : ℝ) : Prop where
  rankOne : ∃ v : Fin T.n → Fin d → ℂ, (∀ i, v i ≠ 0) ∧
    ∀ i, T.A i = vecMulVec (v i) (star (v i))
  defect : ∀ w : Fin T.n → ℝ, (∀ i, 0 ≤ w i) → support w ≤ 2*d →
    ((d:ℝ) - (1 - op T w).rank)^2 ≤ support w
  edge : ∀ w : Fin T.n → ℝ, (∀ i, 0 ≤ w i) →
    (support w : ℝ) ≤ d + Real.sqrt (2*d) → ∃ x : Fin d → ℂ,
      (star x ⬝ᵥ x).re = 1 ∧ (4-η)*mass T w ≤ (star x ⬝ᵥ (op T w *ᵥ x)).re

theorem mass_le {T : Target d} {η : ℝ} (F : Frame T η) (heta : η < 4)
    (w : Fin T.n → ℝ) (hw : ∀ i, 0 ≤ w i) (hp : (1 - op T w).PosSemidef)
    (hr : support w + (1 - op T w).rank ≤ 2*d) : mass T w ≤ 1/(4-η) := by
  have hr' : (support w : ℝ) + (1 - op T w).rank ≤ 2*(d:ℝ) := by exact_mod_cast hr
  have hcap := ConverseXIV.support_le (k := 2) (d := d) (by positivity) hr'
    (F.defect w hw (by omega))
  rw [show (2:ℝ)-1 = 1 by norm_num,one_mul] at hcap
  obtain ⟨x,hx,he⟩ := F.edge w hw hcap
  have h := (Complex.nonneg_iff.mp (hp.2 x)).1
  rw [sub_mulVec, one_mulVec, dotProduct_sub, Complex.sub_re, hx] at h
  rw [le_div_iff₀ (sub_pos.mpr heta), mul_comm]
  exact he.trans (sub_nonneg.mp h)

theorem frame_bound {T : Target d} {η : ℝ} (F : Frame T η) (heta : η < 4)
    {q : ℝ} (hq : q ∈ attainable T) : q ≤ 1/(4-η) := by
  obtain ⟨v,hv,hA⟩ := F.rankOne
  obtain ⟨Ω,inst,p,w,hp,h1,hw,he,hps,hr⟩ := ReductionXV.reduce T v hv hA hq
  have hn : (T.n : ℝ) ≠ 0 := (Nat.cast_pos.mpr T.pos).ne'
  calc
    q = ∑ z, p z * mass T (w z) := by
      simp only [mass, ← mul_div_assoc, ← Finset.sum_div, Finset.mul_sum]
      rw [sum_comm]
      simp only [he, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp
    _ ≤ ∑ z, p z * (1/(4-η)) := sum_le_sum fun z _ =>
      mul_le_mul_of_nonneg_left (mass_le F heta (w z) (hw z) (hps z) (hr z)) (hp z)
    _ = _ := by rw [← sum_mul, h1, one_mul]

theorem worst_le {j : ℕ} {T : Target (j+1)} {η : ℝ} (F : Frame T η) (heta : η < 4) :
    Q j ≤ 1/(4-η) := by
  have hb : BddBelow (Set.range fun T : Target (j+1) => sSup (attainable T)) := by
    refine ⟨0, ?_⟩
    rintro _ ⟨T,rfl⟩
    exact Real.sSup_nonneg (fun _ ha => ha.1.1)
  exact (ciInf_le hb T).trans (csSup_le ⟨_,quarter_mem _⟩ (fun _ => frame_bound F heta))

def Existence : Prop := ∀ η : ℝ, 0 < η → ∀ᶠ j : ℕ in atTop, ∃ T : Target (j+1), Frame T η

theorem sharp (hex : Existence) : (⨅ j, Q j) = 1/4 ∧ Tendsto Q atTop (𝓝 (1/4)) := by
  have hu (b : ℝ) (hb : 1/4 < b) : ∀ᶠ j : ℕ in atTop, Q j < b := by
    let η := (4 - 1/b)/2
    have hbp : 0 < b := lt_trans (by norm_num) hb
    have hh : 1/b < 4 := by rw [div_lt_iff₀ hbp]; linarith
    have hp : 0 < η := by unfold η; linarith
    have ht : η < 4 := by unfold η; linarith [one_div_pos.mpr hbp]
    have hb' : 1/(4-η)<b := by
      rw [div_lt_iff₀ (sub_pos.mpr ht)]
      have hlt : 1/b < 4-η := by unfold η; linarith
      rw [div_lt_iff₀ hbp, mul_comm] at hlt
      exact hlt
    refine (hex η hp).mono ?_
    rintro j ⟨T,hT⟩
    exact (worst_le hT ht).trans_lt hb'
  refine ⟨le_antisymm ?_ (le_ciInf quarter_le), tendsto_order.mpr
    ⟨fun _ h => Eventually.of_forall (fun j => h.trans_le (quarter_le j)),hu⟩⟩
  by_contra! h
  obtain ⟨j,hj⟩ := (hu _ h).exists
  have hbb : BddBelow (Set.range Q) := ⟨1/4, by rintro _ ⟨i,rfl⟩;exact quarter_le i⟩
  exact not_lt_of_ge (ciInf_le hbb j) hj

end
end NCV.FrameXV
