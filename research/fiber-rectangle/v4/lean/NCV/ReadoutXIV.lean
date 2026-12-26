import Mathlib.LinearAlgebra.Matrix.PosDef

/-!
# Rank-one refinement and completion of a physical readout

Vectors are the adjoints of readout rows. Summing their outer products to the identity
is precisely the isometry condition. The two summands of the raw outcome type are the
successful slots (labeled by the word) and the failure slots, respectively.
-/

namespace NCV.ReadoutXIV

open Matrix
open scoped ComplexOrder

variable {d n m : ℕ}

/-- A PSD matrix is the sum of the outer products of the columns of its square root. -/
private theorem columns {A : Matrix (Fin d) (Fin d) ℂ} (hp : A.PosSemidef) :
    ∃ v : Fin d → Fin d → ℂ, (∑ j, vecMulVec (v j) (star (v j))) = A := by
  refine ⟨fun j i => hp.sqrt i j, ?_⟩
  calc
    _ = hp.sqrt * hp.sqrtᴴ := by
      ext i k
      simp only [Matrix.sum_apply, vecMulVec_apply, Pi.star_apply, mul_apply, conjTranspose_apply]
    _ = A := by rw [hp.posSemidef_sqrt.isHermitian.eq, hp.sqrt_mul_self]

private theorem outer_zero : vecMulVec (0 : Fin d → ℂ) (0 : Fin d → ℂ) = 0 := by
  ext; simp [vecMulVec_apply]

/-- Refine every label and discard precisely the zero columns, retaining the map back
to the original labels, including those whose effect vanishes. -/
theorem refine_povm [NeZero d] [NeZero n] (A : Fin n → Matrix (Fin d) (Fin d) ℂ) (hp : ∀ i, (A i).PosSemidef)
    (h : ∑ i, A i = 1) :
    ∃ (l : ℕ) (_ : 0 < l) (v : Fin l → Fin d → ℂ) (g : Fin l → Fin n),
      (∀ j, v j ≠ 0) ∧ (∑ j, vecMulVec (v j) (star (v j))) = 1 ∧
      ∀ i, (∑ j, if g j = i then vecMulVec (v j) (star (v j)) else 0) = A i := by
  classical
  choose c hc using fun i => columns (hp i)
  let u : Fin n × Fin d → Fin d → ℂ := fun j => c j.1 j.2
  let J := {j : Fin n × Fin d // u j ≠ 0}
  let e := (Fintype.equivFin J).symm
  let f : Fin (Fintype.card J) → Fin n × Fin d := fun j => (e j).val
  let v := fun j => u (f j)
  let g := fun j => (f j).1
  have hg (i : Fin n) : (∑ j, if g j = i then vecMulVec (v j) (star (v j)) else 0) = A i := by
    calc
      _ = ∑ j : Fin n × Fin d, if j.1 = i then vecMulVec (u j) (star (u j)) else 0 := by
        refine Fintype.sum_of_injective f (Subtype.val_injective.comp e.injective) _ _ ?_ ?_
        · intro j hj
          have hz : u j = 0 := by
            by_contra hn
            exact hj ⟨e.symm ⟨j, hn⟩, by simp [f]⟩
          simp [hz, outer_zero]
        · intro j; rfl
      _ = A i := by
        rw [Fintype.sum_prod_type]
        simp [Finset.sum_ite_irrel, u, hc]
  have ht : (∑ j, vecMulVec (v j) (star (v j))) = 1 := by
    rw [← h]
    simp_rw [← hg]
    rw [Finset.sum_comm]
    simp
  have hl : 0 < Fintype.card J := by
    apply Nat.pos_of_ne_zero
    intro hzero
    haveI : IsEmpty (Fin (Fintype.card J)) := ⟨fun j => Nat.not_lt_zero _ (j.isLt.trans_le hzero.le)⟩
    exact zero_ne_one ((Fintype.sum_empty _).symm.trans ht)
  exact ⟨_, hl, v, g, fun j => (e j).property, ht, hg⟩

private theorem outer_sqrt_smul (v : Fin d → ℂ) {t : ℝ} (ht : 0 ≤ t) :
    vecMulVec (Real.sqrt t • v) (star (Real.sqrt t • v)) = t • vecMulVec v (star v) := by
  ext i j
  simp only [vecMulVec_apply, Pi.star_apply, Pi.smul_apply, Matrix.smul_apply,
    star_smul, star_trivial, smul_mul_assoc, mul_smul_comm, smul_smul, Real.mul_self_sqrt ht]

/-- A repeated label uses only one of its slots; the remaining slots carry zero rows.
The last `d` rows realize the entire residual as failure. -/
theorem assemble [NeZero d] [NeZero n] (v : Fin n → Fin d → ℂ) (z : Fin m → Fin n) (w : Fin n → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hz : ∀ i, i ∉ Set.range z → w i = 0)
    (hp : (1 - ∑ i, w i • vecMulVec (v i) (star (v i))).PosDef) :
    ∃ u : Fin m ⊕ Fin d → Fin d → ℂ,
      (∑ j, vecMulVec (u j) (star (u j))) = 1 ∧
      ∀ i, (∑ j : Fin m, if z j = i then vecMulVec (u (.inl j)) (star (u (.inl j))) else 0) =
        w i • vecMulVec (v i) (star (v i)) := by
  classical
  let pick (i : Fin n) : Option (Fin m) := if h : i ∈ Set.range z then some h.choose else none
  let r (j : Fin m) := if pick (z j) = some j then Real.sqrt (w (z j)) • v (z j) else 0
  have hr (i : Fin n) :
      (∑ j, if z j = i then vecMulVec (r j) (star (r j)) else 0) =
        w i • vecMulVec (v i) (star (v i)) := by
    by_cases hi : i ∈ Set.range z
    · have he : z hi.choose = i := hi.choose_spec
      have hpick : pick i = some hi.choose := dif_pos hi
      rw [Finset.sum_eq_single hi.choose]
      · simp only [r, he, hpick, if_true]
        exact outer_sqrt_smul _ (hw i)
      · intro j _ hj
        by_cases hji : z j = i
        · simp [r, hji, hpick, Ne.symm hj, outer_zero]
        · simp [hji]
      · simp
    · have hn : ∀ j, z j ≠ i := fun j hj => hi ⟨j, hj⟩
      simp [hn, hz i hi]
  obtain ⟨b, hb⟩ := columns hp.posSemidef
  refine ⟨Sum.elim r b, ?_, hr⟩
  rw [Fintype.sum_sum_type]
  simp only [Sum.elim_inl, Sum.elim_inr, hb]
  have ht : (∑ j, vecMulVec (r j) (star (r j))) = ∑ i, w i • vecMulVec (v i) (star (v i)) := by
    simp_rw [← hr]
    rw [Finset.sum_comm]
    simp
  rw [ht, add_sub_cancel]

end NCV.ReadoutXIV
