import NCV.UpdateXIV
import NCV.SpectralXIV
import NCV.PathsXIV
import NCV.ReadoutXIV

/-!
# Universal one-shot simulation: from a finite POVM to physical rows

`Simulates A m q` gives a probability distribution on isometries with
`m` success rows and `d` failure rows, and a deterministic label for each
success row. No matrix update, spectrum or transition hypotheses remain.
-/

namespace NCV.QuarterXIV
open Matrix Finset NCV.BarrierXIII
open scoped ComplexOrder Matrix

variable {d n : ℕ} [NeZero d] [NeZero n]

theorem local_step (v : Fin n → Fin d → ℂ) (hv : ∀ i, v i ≠ 0)
    (hs : ∑ i, vecMulVec (v i) (star (v i)) = 1) (φ : ℝ)
    (G : Matrix (Fin d) (Fin d) ℂ) (hG : G.PosDef) (hφ : (trace G⁻¹).re ≤ φ) :
    ∃ p t : Fin n → ℝ, (∑ i, p i) = 1 ∧ ∀ i,
      0 < p i ∧ 0 < t i ∧ p i * t i = 1 / (φ + 1) ∧
      (G + 1 - t i • vecMulVec (v i) (star (v i))).PosDef ∧
      (trace (G + 1 - t i • vecMulVec (v i) (star (v i)))⁻¹).re ≤ φ := by
  have hm : (G + 1).PosDef := hG.add PosDef.one
  obtain ⟨g,hg,h0,h1,h2⟩ := SpectralXIV.gaps hG
  obtain ⟨hb,hc,hb',hc'⟩ := SpectralXIV.scoreData hm v hv hs
  rw [h0] at hφ
  let A := fun i => vecMulVec (v i) (star (v i))
  let H := (G + 1)⁻¹
  let s := fun i => score (trace (H * A i)).re (trace (H * H * A i)).re (potentialDrop g 1)
  let S := ∑ i, s i
  let p := fun i => prob S (s i)
  let t := fun i => weight (φ + 1 / 1) S (s i)
  have cert := barrier_step hg zero_lt_one hφ hb hc (hb'.trans h1) (hc'.trans h2)
  refine ⟨p, t, cert.2.2.1, fun i => ?_⟩
  obtain ⟨hp,ht,he,hl,_,hu⟩ := cert.2.2.2 i
  obtain ⟨hpos,htr⟩ := UpdateXIV.rankOneStep hm (v i) ht hl
  refine ⟨hp,ht,?_,hpos,?_⟩
  · exact he.trans (by rw [div_one])
  · rw [htr, h1]
    exact hu.trans hφ

def Simulates (A : Fin n → Matrix (Fin d) (Fin d) ℂ) (m : ℕ) (q : ℝ) : Prop :=
  ∃ (l : ℕ) (p : (Fin m → Fin l) → ℝ) (g : Fin l → Fin n)
      (u : (Fin m → Fin l) → Fin m ⊕ Fin d → Fin d → ℂ),
    (∀ z, 0 < p z) ∧ (∑ z, p z) = 1 ∧
    (∀ z, (∑ j, vecMulVec (u z j) (star (u z j))) = 1) ∧
    ∀ i, (∑ z, p z • (∑ j : Fin m, if g (z j) = i then
      vecMulVec (u z (.inl j)) (star (u z (.inl j))) else 0)) = q • A i

theorem simulate (A : Fin n → Matrix (Fin d) (Fin d) ℂ)
    (hp : ∀ i, (A i).PosSemidef) (h : ∑ i, A i = 1)
    (m : ℕ) (φ : ℝ) (hφ : 0 < φ) :
    Simulates A m ((m : ℝ) / (((d : ℝ) / φ + m) * (φ + 1))) := by
  obtain ⟨l,hl,v,g,hv,hs,hgroup⟩ := ReadoutXIV.refine_povm A hp h
  haveI : NeZero l := ⟨hl.ne'⟩
  let T := fun j => vecMulVec (v j) (star (v j))
  obtain ⟨p,w,hp',hs',hw,hz,hpos,he⟩ :=
    PathsXIV.iterate T φ hφ (local_step v hv hs φ) m
  choose u hu hread using fun z => ReadoutXIV.assemble v z (w z) (hw z) (hz z) (hpos z)
  refine ⟨l,p,g,u,hp',hs',hu,fun i => ?_⟩
  let R := fun z (j : Fin m) => vecMulVec (u z (.inl j)) (star (u z (.inl j)))
  have regroup (z : Fin m → Fin l) : (∑ j : Fin m, if g (z j) = i then R z j else 0) =
      ∑ a : Fin l, w z a • (if g a = i then T a else 0) := by
    calc
      _ = ∑ a : Fin l, if g a = i then (∑ j : Fin m, if z j = a then R z j else 0) else 0 := by
        have aux (a : Fin l) : (if g a = i then (∑ j : Fin m, if z j = a then R z j else 0) else 0) =
            ∑ j : Fin m, if g a = i then (if z j = a then R z j else 0) else 0 := by
          by_cases hai : g a = i <;> simp [hai]
        simp_rw [aux]
        rw [sum_comm]
        apply sum_congr rfl
        intro j _
        rw [sum_eq_single (z j)]
        · simp
        · intro a _ ha
          simp [Ne.symm ha]
        · simp
      _ = _ := by
        apply sum_congr rfl
        intro a _
        by_cases hai : g a = i
        · rw [if_pos hai, if_pos hai]; exact hread z a
        · simp [hai]
  change (∑ z, p z • (∑ j : Fin m, if g (z j) = i then R z j else 0)) = _
  simp_rw [regroup, Finset.smul_sum, smul_smul]
  rw [sum_comm]
  simp_rw [← Finset.sum_smul, he]
  rw [← Finset.smul_sum]
  exact congrArg (_ • ·) (hgroup i)

theorem quarter (A : Fin n → Matrix (Fin d) (Fin d) ℂ)
    (hp : ∀ i, (A i).PosSemidef) (h : ∑ i, A i = 1) : Simulates A d (1/4) := by
  have hd : 0 < (d : ℝ) := Nat.cast_pos.mpr (NeZero.pos d)
  have he : (d : ℝ) / ((d / (1 : ℝ) + d) * (1 + 1)) = 1/4 := by field_simp; ring
  rw [← he]
  exact simulate A hp h d 1 one_pos

/-- Ancilla dimension a+1. In particular a=1 corresponds to one auxiliary qubit. -/
theorem arbitrary_ancilla (A : Fin n → Matrix (Fin d) (Fin d) ℂ)
    (hp : ∀ i, (A i).PosSemidef) (h : ∑ i, A i = 1) (a : ℕ) (ha : 0 < a) :
    Simulates A (a*d) ((Real.sqrt a / (1 + Real.sqrt a))^2) := by
  have hd : 0 < (d : ℝ) := Nat.cast_pos.mpr (NeZero.pos d)
  have hr : 0 < Real.sqrt (a : ℝ) := Real.sqrt_pos.2 (Nat.cast_pos.mpr ha)
  have he := success_eq hd hr
  rw [Real.sq_sqrt (Nat.cast_nonneg a), success, div_one, mul_one] at he
  rw [div_pow, Real.sq_sqrt (Nat.cast_nonneg a), ← he, ← Nat.cast_mul]
  exact simulate A hp h (a*d) (1 / Real.sqrt a) (by positivity)

omit [NeZero d] [NeZero n] in
/-- Coordinate realization of the readout. The failure effect is not an assumption. -/
theorem as_isometries {A : Fin n → Matrix (Fin d) (Fin d) ℂ} (h : ∑ i, A i = 1)
    {m : ℕ} {q : ℝ} (sim : Simulates A m q) :
    ∃ (l : ℕ) (p : (Fin m → Fin l) → ℝ) (g : Fin l → Fin n)
      (V : (Fin m → Fin l) → Matrix (Fin m ⊕ Fin d) (Fin d) ℂ),
      (∀ z, 0 < p z) ∧ (∑ z, p z) = 1 ∧ (∀ z, (V z)ᴴ * V z = 1) ∧
      (∀ i a b, (∑ z, p z • (∑ j : Fin m, if g (z j) = i then
        star (V z (.inl j) a) * V z (.inl j) b else 0)) = q • A i a b) ∧
      ∀ a b, (∑ z, p z • (∑ j : Fin d, star (V z (.inr j) a) * V z (.inr j) b)) =
        (1-q) • (1 : Matrix (Fin d) (Fin d) ℂ) a b := by
  obtain ⟨l,p,g,u,hp,hs,hu,hg⟩ := sim
  let V := fun z => Matrix.of fun j a => star (u z j a)
  have hV (z) : (V z)ᴴ * V z = 1 := by
    rw [← hu z]
    ext a b
    simp only [V, Matrix.mul_apply, conjTranspose_apply, of_apply, star_star,
      Matrix.sum_apply, vecMulVec_apply, Pi.star_apply]
  refine ⟨l,p,g,V,hp,hs,hV,?_,?_⟩
  · intro i a b
    have hh := congrArg (fun X : Matrix (Fin d) (Fin d) ℂ => X a b) (hg i)
    have ite_mat (P : Prop) [Decidable P] (U : Matrix (Fin d) (Fin d) ℂ) :
        (if P then U else 0) a b = if P then U a b else 0 := by by_cases hP : P <;> simp [hP]
    simp only [Matrix.sum_apply, Matrix.smul_apply, ite_mat, Matrix.zero_apply,
      vecMulVec_apply, Pi.star_apply] at hh
    simpa only [V, of_apply, star_star] using hh
  · intro a b
    have htotal := congrArg (fun f : Fin n → Matrix (Fin d) (Fin d) ℂ => ∑ i, f i)
      (funext hg)
    dsimp only at htotal
    rw [sum_comm] at htotal
    simp only [← Finset.smul_sum] at htotal
    have fold (z : Fin m → Fin l) : (∑ i : Fin n, ∑ j : Fin m, if g (z j) = i then
        vecMulVec (u z (.inl j)) (star (u z (.inl j))) else 0) =
        1 - ∑ j : Fin d, vecMulVec (u z (.inr j)) (star (u z (.inr j))) := by
      rw [sum_comm]
      simp only [sum_ite_eq, mem_univ, if_true]
      exact eq_sub_of_add_eq ((Fintype.sum_sum_type _).symm.trans (hu z))
    simp_rw [fold, smul_sub, sum_sub_distrib, ← sum_smul, hs, one_smul, h] at htotal
    have hf : (∑ z, p z • ∑ j : Fin d, vecMulVec (u z (.inr j)) (star (u z (.inr j)))) =
        (1-q) • (1 : Matrix (Fin d) (Fin d) ℂ) := by
      rw [sub_smul, one_smul, ← htotal, sub_sub_cancel]
    have hh := congrArg (fun X : Matrix (Fin d) (Fin d) ℂ => X a b) hf
    simpa only [V, of_apply, star_star, Matrix.sum_apply, Matrix.smul_apply,
      vecMulVec_apply, Pi.star_apply] using hh

end NCV.QuarterXIV
