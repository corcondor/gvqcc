import NCV.QuarterXIV
import NCV.TiltXIV

/-!
# A strict finite-dimensional gain with one qubit

Saturating each nonzero success operator frees one failure row. Weight the branch
by its original largest eigenvalue, then normalize this law. The scaled rows
cancel the change of weight label by label, including on discarded branches.
-/
namespace NCV.BoostXIV
open Matrix Finset NCV.QuarterXIV
open scoped ComplexOrder Matrix

variable {d n m : ℕ}

private theorem gram (a : Fin m → Fin d → ℂ) :
    (∑ j, vecMulVec (a j) (star (a j))) =
      (of fun i j => star (a i j))ᴴ * (of fun i j => star (a i j)) := by
  ext i j : 1
  simp only [Matrix.sum_apply, vecMulVec_apply, Pi.star_apply, mul_apply,
    of_apply, conjTranspose_apply, star_star]

private theorem scale (v : Fin d → ℂ) {t : ℝ} (ht : 0 ≤ t) :
    vecMulVec (Real.sqrt t • v) (star (Real.sqrt t • v)) = t • vecMulVec v (star v) := by
  ext i j
  simp only [vecMulVec_apply, Pi.star_apply, Pi.smul_apply, Matrix.smul_apply,
    star_smul, star_trivial, smul_mul_assoc, mul_smul_comm, smul_smul, Real.mul_self_sqrt ht]

/-- One physical branch. The scalar `r` may be zero; in that case all original
success effects vanish and the replacement frame receives zero mass. -/
theorem compress [NeZero d] (u : Fin (d + 1) ⊕ Fin d → Fin d → ℂ)
    (hu : (∑ j, vecMulVec (u j) (star (u j))) = 1) :
    ∃ (r : ℝ) (v : Fin (d + 1) ⊕ Fin (d - 1) → Fin d → ℂ),
      0 ≤ r ∧ r ≤ 1 ∧ (∑ j, vecMulVec (v j) (star (v j))) = 1 ∧
      ∀ j, r • vecMulVec (v (.inl j)) (star (v (.inl j))) =
        vecMulVec (u (.inl j)) (star (u (.inl j))) := by
  let a := fun j => u (.inl j)
  let b := fun j => u (.inr j)
  let X := ∑ j, vecMulVec (a j) (star (a j))
  rw [Fintype.sum_sum_type] at hu
  have hb : (∑ j, vecMulVec (b j) (star (b j))) = 1 - X := eq_sub_of_add_eq' hu
  have hX : X.PosSemidef := by
    unfold X
    rw [gram]
    exact posSemidef_conjTranspose_mul_self _
  have hI : (1 - X).PosSemidef := by
    rw [← hb, gram]
    exact posSemidef_conjTranspose_mul_self _
  by_cases hn : X = 0
  · have hzero : ∀ j, a j = 0 := by
      unfold X at hn
      rw [gram, conjTranspose_mul_self_eq_zero] at hn
      intro j
      funext k
      have hk := congrArg (fun M : Matrix (Fin (d+1)) (Fin d) ℂ => M j k) hn
      simpa using hk
    let c : Fin (d+1) → Fin d → ℂ := Fin.cons 0 b
    refine ⟨0, Sum.elim c (fun _ => 0), le_rfl, zero_le_one, ?_, ?_⟩
    · have h0 : vecMulVec (0 : Fin d → ℂ) (0 : Fin d → ℂ) = 0 := by
        ext; simp [vecMulVec_apply]
      rw [Fintype.sum_sum_type, Fin.sum_univ_succ]
      simp [c, h0, hb, hn]
    · intro j
      rw [zero_smul]
      change 0 = vecMulVec (a j) (star (a j))
      rw [hzero]
      ext; simp [vecMulVec_apply]
  obtain ⟨k, _, hr, hr1, _, _, f, hf⟩ := TiltXIV.saturate hX hI hn
  let r := hX.1.eigenvalues k
  let c := fun j => Real.sqrt (1 / r) • a j
  have hc (j) : vecMulVec (c j) (star (c j)) = (1 / r) • vecMulVec (a j) (star (a j)) :=
    scale _ (one_div_pos.mpr hr).le
  refine ⟨r, Sum.elim c f, hr.le, hr1, ?_, ?_⟩
  · rw [Fintype.sum_sum_type]
    simp only [Sum.elim_inl, Sum.elim_inr, hc, ← Finset.smul_sum, hf]
    exact add_sub_cancel _ _
  · intro j
    simp only [Sum.elim_inl, hc, smul_smul]
    rw [one_div, mul_inv_cancel₀ hr.ne', one_smul]

/-- Physical simulation with `d + 1` successful rows and `d - 1` failure rows.
Zero probabilities are allowed because a branch may have had zero success. -/
def Boosted (A : Fin n → Matrix (Fin d) (Fin d) ℂ) (q : ℝ) : Prop :=
  ∃ (l : ℕ) (p : (Fin (d + 1) → Fin l) → ℝ) (g : Fin l → Fin n)
      (u : (Fin (d + 1) → Fin l) → Fin (d + 1) ⊕ Fin (d - 1) → Fin d → ℂ),
    (∀ z, 0 ≤ p z) ∧ (∑ z, p z) = 1 ∧
    (∀ z, (∑ j, vecMulVec (u z j) (star (u z j))) = 1) ∧
    ∀ i, (∑ z, p z • (∑ j : Fin (d + 1), if g (z j) = i then
      vecMulVec (u z (.inl j)) (star (u z (.inl j))) else 0)) = q • A i

/-- Transfer an entire finite simulation, retaining at least the original success. -/
theorem tilt [NeZero d] (A : Fin n → Matrix (Fin d) (Fin d) ℂ)
    (h : ∑ i, A i = 1) {q : ℝ} (hq : 0 < q) (hs : Simulates A (d + 1) q) :
    ∃ q' : ℝ, q ≤ q' ∧ Boosted A q' := by
  classical
  obtain ⟨l, p, g, u, hp, hp1, hu, he⟩ := hs
  choose r v hr hr1 hv hv' using fun z => compress (u z) (hu z)
  let B := fun (z : Fin (d + 1) → Fin l) (i : Fin n) =>
    ∑ j : Fin (d + 1), if g (z j) = i then
      vecMulVec (v z (.inl j)) (star (v z (.inl j))) else 0
  have hb (i : Fin n) : (∑ z, (p z * r z) • B z i) = q • A i := by
    rw [← he]
    refine sum_congr rfl fun z _ => ?_
    rw [MulAction.mul_smul]
    congr 1
    unfold B
    rw [Finset.smul_sum]
    refine sum_congr rfl fun j _ => ?_
    by_cases hj : g (z j) = i
    · rw [if_pos hj, if_pos hj, hv']
    · rw [if_neg hj, if_neg hj, smul_zero]
  let Z := ∑ z, p z * r z
  have hpr (z) : 0 ≤ p z * r z := mul_nonneg (hp z).le (hr z)
  have hZ : 0 < Z := by
    refine lt_of_le_of_ne (sum_nonneg fun z _ => hpr z) ?_
    intro h0
    have hz (z) : p z * r z = 0 :=
      (sum_eq_zero_iff_of_nonneg (fun y _ => hpr y)).mp h0.symm z (mem_univ z)
    have hz' (i) : q • A i = 0 := by rw [← hb]; simp [hz]
    have hq1 : q • (1 : Matrix (Fin d) (Fin d) ℂ) = 0 := by
      rw [← h, Finset.smul_sum]
      simp [hz']
    exact smul_ne_zero hq.ne' one_ne_zero hq1
  have hZ1 : Z ≤ 1 :=
    (sum_le_sum (fun z _ => mul_le_of_le_one_right (hp z).le (hr1 z))).trans_eq hp1
  refine ⟨q / Z, (le_div_iff₀ hZ).mpr (mul_le_of_le_one_right hq.le hZ1),
    l, fun z => p z * r z / Z, g, v, fun z => div_nonneg (hpr z) hZ.le, ?_, hv, ?_⟩
  · rw [← sum_div]
    exact div_self hZ.ne'
  · intro i
    change (∑ z, (p z * r z / Z) • B z i) = _
    calc
      _ = Z⁻¹ • ∑ z, (p z * r z) • B z i := by
        rw [Finset.smul_sum]
        refine sum_congr rfl fun z _ => ?_
        rw [smul_smul, div_eq_mul_inv, mul_comm]
      _ = _ := by rw [hb, smul_smul, div_eq_mul_inv, mul_comm]

/-- Quantitative lower bound using the barrier with `φ = 1` and `d + 1` steps. -/
theorem boost_bound [NeZero d] [NeZero n] (A : Fin n → Matrix (Fin d) (Fin d) ℂ)
    (hp : ∀ i, (A i).PosSemidef) (h : ∑ i, A i = 1) :
    ∃ q : ℝ, ((d : ℝ) + 1) / (2 * (2 * d + 1)) ≤ q ∧ Boosted A q := by
  have hs := simulate A hp h (d + 1) 1 one_pos
  rw [Nat.cast_add, Nat.cast_one, div_one,
    show ((d : ℝ) + (d + 1)) * (1 + 1) = 2 * (2 * d + 1) by ring] at hs
  exact tilt A h (by positivity) hs

/-- In every fixed positive dimension one qubit strictly beats one quarter. -/
theorem boost [NeZero d] [NeZero n] (A : Fin n → Matrix (Fin d) (Fin d) ℂ)
    (hp : ∀ i, (A i).PosSemidef) (h : ∑ i, A i = 1) :
    ∃ q : ℝ, 1 / 4 < q ∧ Boosted A q := by
  obtain ⟨q, hq, hq'⟩ := boost_bound A hp h
  refine ⟨q, lt_of_lt_of_le ?_ hq, hq'⟩
  rw [div_lt_div_iff₀ (by norm_num) (by positivity)]
  linarith

end NCV.BoostXIV
