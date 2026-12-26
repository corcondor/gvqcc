import NCV.OptimalXIV
import NCV.RankXIII

/-! A finite-law relaxation of exact raw readout in arbitrary dimension. -/
noncomputable section
namespace NCV.ReductionXV
open Matrix Finset OptimalXIV
open scoped ComplexOrder Matrix Classical

private abbrev R (d : ℕ) := Fin d ⊕ Fin d
private abbrev Vec (d : ℕ) := Fin d → ℂ
private abbrev Mat (d : ℕ) := Matrix (Fin d) (Fin d) ℂ
variable {d : ℕ}

private def outer (v : Vec d) : Mat d := vecMulVec v (star v)

private theorem scale (v : Vec d) {t : ℝ} (ht : 0 ≤ t) :
    outer (Real.sqrt t • v) = t • outer v := by
  ext i j
  simp only [outer, vecMulVec_apply, Pi.star_apply, Pi.smul_apply, Matrix.smul_apply,
    star_smul, star_trivial, smul_mul_assoc, mul_smul_comm, smul_smul, Real.mul_self_sqrt ht]

private theorem scaleC (v : Vec d) (c : ℂ) :
    outer (c • v) = Complex.normSq c • outer v := by
  ext i j
  simp only [outer, vecMulVec_apply, Pi.star_apply, Pi.smul_apply, Matrix.smul_apply,
    smul_eq_mul, Complex.star_def, map_mul, Complex.real_smul, ← Complex.mul_conj]
  ring

/-- After weighting the rows by the square root of the seed probability,
rank-one rigidity applies to all rows of a label simultaneously. -/
private theorem rigid {Ω : Type} [Fintype Ω] (p : Ω → ℝ) (hp : ∀ z, 0 ≤ p z)
    (x : Ω → R d → Vec d) (v : Vec d) (hv : v ≠ 0) {c : ℝ}
    (h : (∑ z, p z • ∑ r, outer (x z r)) = c • outer v)
    (z : Ω) (hz : p z ≠ 0) :
    ∃ w : ℝ, 0 ≤ w ∧ (∑ r, outer (x z r)) = w • outer v := by
  let y (j : Ω × R d) := Real.sqrt (p j.1) • x j.1 j.2
  have hy : (∑ j, outer (y j)) = c • outer v := by
    rw [Fintype.sum_prod_type]
    simpa only [y, scale _ (hp _), Finset.smul_sum] using h
  let col (u : Vec d) : Matrix (Fin d) (Fin 1) ℂ := Matrix.of fun a _ => u a
  have hc : (∑ j, RankXIII.projector (col (y j))) = (c : ℂ) • RankXIII.projector (col v) := by
    apply Matrix.ext
    intro a b
    simpa only [Matrix.sum_apply, Matrix.smul_apply, RankXIII.projector, col, of_apply,
      outer, vecMulVec_apply, Pi.star_apply, Complex.star_def, Complex.real_smul, smul_eq_mul]
      using congrArg (fun M : Mat d => M a.1 b.1) hy
  obtain ⟨a, ha⟩ : ∃ a, v a ≠ 0 := by
    by_contra! h0
    exact hv (funext h0)
  let coeff (r : R d) := y (z,r) a / v a
  have hd (r : R d) : y (z,r) = coeff r • v := by
    have he := RankXIII.branch_parallel (fun j => col (y j)) (col v) hc a 0 ha (z,r)
    exact funext fun k => congrArg (fun M : Matrix (Fin d) (Fin 1) ℂ => M k 0) he
  refine ⟨(p z)⁻¹ * ∑ r, Complex.normSq (coeff r), mul_nonneg (inv_nonneg.mpr (hp z))
    (sum_nonneg (fun _ _ => Complex.normSq_nonneg _)), ?_⟩
  have he : p z • (∑ r, outer (x z r)) = (∑ r, Complex.normSq (coeff r)) • outer v := by
    rw [Finset.smul_sum, Finset.sum_smul]
    apply sum_congr rfl
    intro r _
    rw [← scale _ (hp z)]
    change outer (y (z,r)) = _
    rw [hd, scaleC]
  rw [← smul_smul, ← he, inv_smul_smul₀ hz]

variable {n : ℕ}

private def block (u : R d → Vec d) (l : R d → Option (Fin n)) (i : Fin n) : Mat d :=
  ∑ r, if l r = some i then outer (u r) else 0

private theorem block_mask (u : R d → Vec d) (l : R d → Option (Fin n)) (i : Fin n) :
    block u l i = ∑ r, outer (if l r = some i then u r else 0) := by
  apply sum_congr rfl
  intro r _
  by_cases hr : l r = some i <;> ext a b <;> simp [hr, outer, vecMulVec_apply]

/-- The failure effect factors through the space indexed by failed slots. -/
private theorem failure (u : R d → Vec d) (l : R d → Option (Fin n))
    (hu : ∑ r, outer (u r) = 1) :
    (1 - ∑ i, block u l i).PosSemidef ∧
    (1 - ∑ i, block u l i).rank ≤ (univ.filter (fun r => l r = none)).card := by
  let s := univ.filter (fun r => l r = none)
  let B : Matrix (Fin d) s ℂ := Matrix.of fun a r => u r.val a
  have he : 1 - ∑ i, block u l i = ∑ r ∈ s, outer (u r) := by
    unfold block s
    rw [sum_filter, ← hu, sum_comm, ← sum_sub_distrib]
    apply sum_congr rfl
    intro r _
    cases hr : l r <;> simp
  have hB : ∑ r ∈ s, outer (u r) = B * Bᴴ := by
    rw [← sum_attach s (fun r => outer (u r)), ← univ_eq_attach]
    apply Matrix.ext
    intro a b
    simp only [Matrix.sum_apply, outer, vecMulVec_apply, Pi.star_apply, Matrix.mul_apply,
      B, of_apply, conjTranspose_apply]
  rw [he, hB]
  exact ⟨posSemidef_self_mul_conjTranspose B,
    (rank_mul_le_left B Bᴴ).trans (B.rank_le_card_width.trans (Fintype.card_coe s).le)⟩

/-- Counting distinct successful labels only charges one slot per label. -/
private theorem branch (u : R d → Vec d) (l : R d → Option (Fin n))
    (hu : ∑ r, outer (u r) = 1) (A : Fin n → Mat d) (hne : ∀ i, A i ≠ 0)
    (w : Fin n → ℝ) (hw : ∀ i, block u l i = w i • A i) :
    (1 - ∑ i, w i • A i).PosSemidef ∧ (univ.filter (fun i => w i ≠ 0)).card +
      (1 - ∑ i, w i • A i).rank ≤ 2*d := by
  let s := univ.filter (fun i => w i ≠ 0)
  let good := univ.filter (fun r => l r ≠ none)
  have hsub : s.image some ⊆ good.image l := by
    intro b hb
    obtain ⟨i, hi, rfl⟩ := mem_image.mp hb
    obtain ⟨r, hr⟩ : ∃ r, l r = some i := by
      by_contra! h
      have h0 : block u l i = 0 := by simp [block, h]
      rw [hw] at h0
      exact (mem_filter.mp hi).2 ((smul_eq_zero.mp h0).resolve_right (hne i))
    exact mem_image.mpr ⟨r, by simp [good, hr], hr⟩
  have hc : s.card ≤ good.card := by
    rw [← card_image_of_injective s (Option.some_injective (Fin n))]
    exact (card_le_card hsub).trans card_image_le
  have hf := failure u l hu
  simp_rw [hw] at hf
  refine ⟨hf.1, (Nat.add_le_add hc hf.2).trans ?_⟩
  rw [Nat.add_comm, filter_card_add_filter_neg_card_eq_card]
  simp [R, two_mul]

/-- Every exact raw protocol on nonzero rank-one effects induces a finite law
on weights. The label means equal `q`, and the residual rank plus the support
size fits into the physical rows of every branch, even at zero-mass seeds. -/
theorem reduce {d : ℕ} (T : NCV.OptimalXIV.Target d) (v : Fin T.n → Fin d → ℂ)
    (hv : ∀ i, v i ≠ 0) (hA : ∀ i, T.A i = vecMulVec (v i) (star (v i)))
    {q : ℝ} (hq : q ∈ NCV.OptimalXIV.attainable T) :
    ∃ (Ω : Type) (_ : Fintype Ω) (p : Ω → ℝ) (w : Ω → Fin T.n → ℝ),
      (∀ z, 0 ≤ p z) ∧ (∑ z, p z) = 1 ∧ (∀ z i, 0 ≤ w z i) ∧
      (∀ i, ∑ z, p z * w z i = q) ∧
      (∀ z, (1 - ∑ i, w z i • T.A i).PosSemidef) ∧
      ∀ z, (Finset.univ.filter (fun i => w z i ≠ 0)).card +
        (1 - ∑ i, w z i • T.A i).rank ≤ 2*d := by
  obtain ⟨_, Ω, inst, p, V, l, hp, hs, hV, hsim⟩ := hq
  let u (z : Ω) (r : R d) : Vec d := star (V z r)
  have hu (z : Ω) : ∑ r, outer (u z r) = 1 := by
    rw [← hV z]
    apply Matrix.ext
    intro a b
    simp only [u, outer, Matrix.sum_apply, vecMulVec_apply, Pi.star_apply,
      star_star, Matrix.mul_apply, conjTranspose_apply]
  have he (i : Fin T.n) : ∑ z, p z • block (u z) (l z) i = q • T.A i := by
    apply Matrix.ext
    intro a b
    rw [Matrix.sum_apply, Matrix.smul_apply, ← hsim i a b]
    apply sum_congr rfl
    intro z _
    rw [Matrix.smul_apply, block, Matrix.sum_apply]
    apply congrArg (p z • ·)
    apply sum_congr rfl
    intro r _
    by_cases hl : l z r = some i <;> simp [hl, outer, u, vecMulVec_apply]
  have hne (i : Fin T.n) : T.A i ≠ 0 := by
    obtain ⟨a, ha⟩ : ∃ a, v i a ≠ 0 := by
      by_contra! h0
      exact hv i (funext h0)
    intro h0
    rw [hA] at h0
    have h := congrArg (fun M : Mat d => M a a) h0
    simp [vecMulVec_apply, ha] at h
  have hex (z : Ω) (i : Fin T.n) : ∃ t : ℝ, 0 ≤ t ∧ (p z = 0 → t = 0) ∧
      (p z ≠ 0 → block (u z) (l z) i = t • T.A i) := by
    by_cases hz : p z = 0
    · exact ⟨0, le_rfl, fun _ => rfl, fun h => (h hz).elim⟩
    obtain ⟨t, ht, heq⟩ := rigid p hp (fun y r => if l y r = some i then u y r else 0)
      (v i) (hv i) (c := q) (by simpa only [block_mask, hA, outer] using he i) z hz
    exact ⟨t, ht, fun h => (hz h).elim, fun _ => by rw [block_mask, hA]; exact heq⟩
  choose w hw hw0 hwpos using hex
  have hbranch (z : Ω) : (1 - ∑ i, w z i • T.A i).PosSemidef ∧
      (univ.filter (fun i => w z i ≠ 0)).card + (1 - ∑ i, w z i • T.A i).rank ≤ 2*d := by
    by_cases hz : p z = 0
    · have hz0 (i : Fin T.n) := hw0 z i hz
      simp [hz0, PosSemidef.one, Matrix.rank_one, two_mul]
    exact branch (u z) (l z) (hu z) T.A hne (w z) (fun i => hwpos z i hz)
  refine ⟨Ω, inst, p, w, hp, hs, hw, ?_, fun z => (hbranch z).1, fun z => (hbranch z).2⟩
  intro i
  apply smul_left_injective ℝ (hne i)
  change (∑ z, p z * w z i) • T.A i = q • T.A i
  rw [Finset.sum_smul, ← he]
  apply sum_congr rfl
  intro z _
  by_cases hz : p z = 0
  · simp [hz]
  rw [hwpos z i hz, smul_smul]

end NCV.ReductionXV
