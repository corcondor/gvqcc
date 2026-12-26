import NCV.BoostXIV
import NCV.QuarterXIV
import NCV.ConverseXIV

/-!
# The worst-case constant in the raw readout model

Inputs have dimension `j+1`. Branches can use any number of their `2d`
rows for success, not only `d`. Sampling the entire classical relabeling
in advance is represented by taking more seeds. The lower theorem is
unconditional. The upper theorem below is conditional on `HardTargets`;
in particular this file does NOT formalize the random frame theorem.
-/

namespace NCV.OptimalXIV
open Matrix Finset Filter Topology NCV.ConverseXIV
open scoped ComplexOrder Matrix

structure Target (d : ℕ) where
  n : ℕ
  pos : 0 < n
  A : Fin n → Matrix (Fin d) (Fin d) ℂ
  psd : ∀ i, (A i).PosSemidef
  total : ∑ i, A i = 1

/-- A raw outcome may be sent to any label or to `none` (failure).
The isometry and success identities force failure equal to (1-q)I. -/
def attainable {d : ℕ} (T : Target d) : Set ℝ :=
  {q | q ∈ Set.Icc (0:ℝ) 1 ∧ ∃ (Ω : Type) (_ : Fintype Ω) (p : Ω → ℝ)
     (V : Ω → Matrix (Fin d ⊕ Fin d) (Fin d) ℂ)
     (label : Ω → Fin d ⊕ Fin d → Option (Fin T.n)),
      (∀ z, 0 ≤ p z) ∧ (∑ z, p z) = 1 ∧ (∀ z, (V z)ᴴ * V z = 1) ∧
      ∀ i a b, (∑ z, p z • (∑ r, if label z r = some i then
        star (V z r a) * V z r b else 0)) = q • T.A i a b}

theorem quarter_mem {d : ℕ} [NeZero d] (T : Target d) : (1/4 : ℝ) ∈ attainable T := by
  haveI : NeZero T.n := ⟨T.pos.ne'⟩
  obtain ⟨l,p,g,V,hp,hs,hV,hg,_⟩ := QuarterXIV.as_isometries T.total
    (QuarterXIV.quarter T.A T.psd T.total)
  let label := fun z : Fin d → Fin l => Sum.elim (fun a => some (g (z a)))
    (fun _ : Fin d => none)
  refine ⟨by constructor <;> norm_num, (Fin d → Fin l), inferInstance,p,V,label,
    fun z => (hp z).le, hs, hV, fun i a b => ?_⟩
  simpa [Fintype.sum_sum_type, label] using hg i a b

noncomputable def Q (j : ℕ) := ⨅ T : Target (j+1), sSup (attainable T)

/-- No extra assumptions on the target or its rank. -/
theorem quarter_le (j : ℕ) : 1/4 ≤ Q j := by
  let E : Target (j+1) := ⟨1, by decide, fun _ => 1, fun _ => PosSemidef.one, by simp⟩
  haveI : Nonempty (Target (j+1)) := ⟨E⟩
  apply le_ciInf
  intro T
  exact le_csSup (show BddAbove (attainable T) from ⟨1, fun _ h => h.1.2⟩) (quarter_mem T)

/-- The mathematical inputs missing on the converse side: the existence
of hard frames for arbitrarily small tolerances and all sufficiently large
dimensions, together with the relaxation of all their exact protocols. -/
def HardTargets : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ᶠ j : ℕ in atTop, ∃ (η : ℝ) (E : Set Branch) (T : Target (j+1)),
    0 < η ∧ η < ε ∧ Hard 2 (↑j + 1) 4 η E ∧ attainable T ⊆ mixtureValues E

theorem sharp_quarter (cert : HardTargets) :
    (⨅ j, Q j) = 1/4 ∧ Tendsto Q atTop (𝓝 (1/4)) := by
  apply infimum_and_limit (k := 2) (by norm_num : (0:ℝ)<4) Q quarter_le
  intro ε hε
  refine (cert (min ε 4) (by positivity)).mono ?_
  rintro j ⟨η, E, T, hη, hlt, h, hrelax⟩
  refine ⟨η, E, hη, (lt_min_iff.mp hlt).1, h, ?_⟩
  exact h.worst_le_value hη (lt_min_iff.mp hlt).2 attainable T (fun _ _ hx => hx.1.1)
    ⟨_,quarter_mem T⟩ hrelax

/-- Reindexing a boosted frame: d+1 success slots and d-1 failure slots
are still exactly two copies of the input dimension. -/
theorem of_boost {d : ℕ} [NeZero d] (T : Target d) {q : ℝ} (hn : 0 ≤ q)
    (h : BoostXIV.Boosted T.A q) : q ∈ attainable T := by
  obtain ⟨l,p,g,u,hp,hs,hu,hg⟩ := h
  let W := Fin (d+1) → Fin l
  let J := Fin (d+1) ⊕ Fin (d-1)
  let e : (Fin d ⊕ Fin d) ≃ J := Fintype.equivOfCardEq (by
    simp only [J,Fintype.card_sum,Fintype.card_fin]
    have := NeZero.pos d
    omega)
  let U := fun z : W => (Matrix.of fun i a => star (u z (e i) a))
  let b := fun z : W => Sum.elim (fun j => some (g (z j))) (fun _ : Fin (d-1) => none)
  have hU (z : W) : (U z)ᴴ * U z = 1 := by
    rw [← hu z]
    ext a c
    simp only [U, Matrix.mul_apply, Matrix.sum_apply, conjTranspose_apply,
      of_apply, star_star, vecMulVec_apply, Pi.star_apply]
    exact e.sum_comp (fun j => u z j a * star (u z j c))
  have hle : q ≤ 1 := by
    let f (z : W) (j : J) := Complex.normSq (u z j 0)
    have hf (z : W) : (∑ j : Fin (d+1), f z (.inl j)) ≤ 1 := by
      have h' := congrArg (fun B : Matrix (Fin d) (Fin d) ℂ => (B 0 0).re) (hu z)
      simp only [Fintype.sum_sum_type, Matrix.add_apply, Matrix.sum_apply, Complex.add_re,
        Complex.re_sum, vecMulVec_apply, Pi.star_apply, Complex.star_def, Complex.mul_conj,
        Complex.ofReal_re, Matrix.one_apply_eq, Complex.one_re] at h'
      exact h' ▸ le_add_of_nonneg_right (sum_nonneg (fun j _ => Complex.normSq_nonneg _))
    have htotal : (∑ z, p z • ∑ j : Fin (d+1), vecMulVec (u z (.inl j)) (star (u z (.inl j)))) =
        q • (1 : Matrix (Fin d) (Fin d) ℂ) := by
      have ht := congrArg (fun f : Fin T.n → Matrix (Fin d) (Fin d) ℂ => ∑ i, f i)
        (funext hg)
      dsimp only at ht
      rw [sum_comm] at ht
      simp only [← Finset.smul_sum, T.total] at ht
      have hgroup (z : W) : (∑ i : Fin T.n, ∑ j : Fin (d+1), if g (z j) = i then
          vecMulVec (u z (.inl j)) (star (u z (.inl j))) else 0) =
          ∑ j : Fin (d+1), vecMulVec (u z (.inl j)) (star (u z (.inl j))) := by
        rw [sum_comm]; simp
      simp_rw [hgroup] at ht
      exact ht
    have h' := congrArg (fun B : Matrix (Fin d) (Fin d) ℂ => (B 0 0).re) htotal
    simp only [Matrix.sum_apply, Complex.re_sum, vecMulVec_apply, Pi.star_apply,
      Matrix.smul_apply, Complex.smul_re, smul_eq_mul, Complex.star_def, Complex.mul_conj,
      Complex.ofReal_re, Matrix.one_apply_eq, Complex.one_re, mul_one] at h'
    exact (le_of_eq h'.symm).trans ((sum_le_sum (fun z _ =>
      mul_le_of_le_one_right (hp z) (hf z))).trans_eq hs)
  refine ⟨⟨hn,hle⟩,W,inferInstance,p,U,fun z r => b z (e r), hp,hs,hU,fun i a c => ?_⟩
  have hh := congrArg (fun X : Matrix (Fin d) (Fin d) ℂ => X a c) (hg i)
  have ite_mat (P : Prop) [Decidable P] (M : Matrix (Fin d) (Fin d) ℂ) :
      (if P then M else 0) a c = if P then M a c else 0 := by by_cases hP : P <;> simp [hP]
  simp only [Matrix.sum_apply, Matrix.smul_apply, ite_mat,
      vecMulVec_apply, Pi.star_apply] at hh
  refine Eq.trans ?_ hh
  refine sum_congr rfl (fun z _ => congrArg (p z • ·) ?_)
  let f := fun j => if b z j = some i then u z j a * star (u z j c) else 0
  have he : (∑ r, f (e r)) = ∑ j, f j := e.sum_comp f
  rw [Fintype.sum_sum_type] at he
  simpa [b, U, f] using he

/-- The infimum over all finite measurements at any fixed d is strictly
larger than 1/4; this does not assume an infimizing target exists. -/
theorem quarter_strict (j : ℕ) : 1/4 < Q j := by
  let d := j+1
  let E : Target (j+1) := ⟨1, by decide, fun _ => 1, fun _ => PosSemidef.one, by simp⟩
  haveI : Nonempty (Target (j+1)) := ⟨E⟩
  have hq : (1 : ℝ)/4 < ((d : ℝ)+1)/(2*(2*d+1)) := by
    rw [div_lt_div_iff₀ (by norm_num) (by positivity)]
    linarith
  apply hq.trans_le
  apply le_ciInf
  intro T
  haveI : NeZero T.n := ⟨T.pos.ne'⟩
  obtain ⟨q,hb,sim⟩ := BoostXIV.boost_bound T.A T.psd T.total
  exact hb.trans (le_csSup (show BddAbove (attainable T) from ⟨1, fun _ h => h.1.2⟩)
    (of_boost T ((by norm_num : (0:ℝ) ≤ 1/4).trans (hq.le.trans hb)) sim))

end NCV.OptimalXIV
