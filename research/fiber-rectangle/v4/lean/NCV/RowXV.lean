import NCV.OptimalXIV
import NCV.RankXIII

/-! Reduction of qutrit readout to a bound on weighted sets of at most six rays. -/
noncomputable section
namespace NCV.RowXV
open Matrix Finset OptimalXIV
open scoped ComplexOrder Matrix Classical

private abbrev R := Fin 3 ⊕ Fin 3
private abbrev Vec := Fin 3 → ℂ
private abbrev Mat := Matrix (Fin 3) (Fin 3) ℂ
private def outer (v : Vec) : Mat := vecMulVec v (star v)

private theorem scale (v : Vec) {t : ℝ} (ht : 0 ≤ t) :
    outer (Real.sqrt t • v) = t • outer v := by
  ext i j
  simp only [outer, vecMulVec_apply, Pi.star_apply, Pi.smul_apply, Matrix.smul_apply,
    star_smul, star_trivial, smul_mul_assoc, mul_smul_comm, smul_smul, Real.mul_self_sqrt ht]

private theorem scaleC (v : Vec) (c : ℂ) :
    outer (c • v) = Complex.normSq c • outer v := by
  ext i j
  simp only [outer, vecMulVec_apply, Pi.star_apply, Pi.smul_apply, Matrix.smul_apply,
    smul_eq_mul, Complex.star_def, map_mul, Complex.real_smul, ← Complex.mul_conj]
  ring

/-- After weighting the rows by the square root of the seed probability,
rank-one rigidity applies to all rows of a label simultaneously. -/
private theorem rigid {Ω : Type} [Fintype Ω] (p : Ω → ℝ) (hp : ∀ z, 0 ≤ p z)
    (x : Ω → R → Vec) (v : Vec) (hv : v ≠ 0) {c : ℝ}
    (h : (∑ z, p z • ∑ r, outer (x z r)) = c • outer v)
    (z : Ω) (hz : p z ≠ 0) :
    ∃ w : ℝ, 0 ≤ w ∧ (∑ r, outer (x z r)) = w • outer v := by
  let y (j : Ω × R) := Real.sqrt (p j.1) • x j.1 j.2
  have hy : (∑ j, outer (y j)) = c • outer v := by
    rw [Fintype.sum_prod_type]
    simpa only [y, scale _ (hp _), Finset.smul_sum] using h
  let col (u : Vec) : Matrix (Fin 3) (Fin 1) ℂ := Matrix.of fun a _ => u a
  have hc : (∑ j, RankXIII.projector (col (y j))) = (c : ℂ) • RankXIII.projector (col v) := by
    apply Matrix.ext
    intro a b
    simpa only [Matrix.sum_apply, Matrix.smul_apply, RankXIII.projector, col, of_apply,
      outer, vecMulVec_apply, Pi.star_apply, Complex.star_def, Complex.real_smul, smul_eq_mul]
      using congrArg (fun M : Mat => M a.1 b.1) hy
  obtain ⟨a, ha⟩ : ∃ a, v a ≠ 0 := by
    by_contra! h0
    exact hv (funext h0)
  let d (r : R) := y (z,r) a / v a
  have hd (r : R) : y (z,r) = d r • v := by
    have he := RankXIII.branch_parallel (fun j => col (y j)) (col v) hc a 0 ha (z,r)
    exact funext fun k => congrArg (fun M : Matrix (Fin 3) (Fin 1) ℂ => M k 0) he
  refine ⟨(p z)⁻¹ * ∑ r, Complex.normSq (d r), mul_nonneg (inv_nonneg.mpr (hp z))
    (sum_nonneg (fun _ _ => Complex.normSq_nonneg _)), ?_⟩
  have he : p z • (∑ r, outer (x z r)) = (∑ r, Complex.normSq (d r)) • outer v := by
    rw [Finset.smul_sum, Finset.sum_smul]
    apply sum_congr rfl
    intro r _
    rw [← scale _ (hp z)]
    change outer (y (z,r)) = _
    rw [hd, scaleC]
  rw [← smul_smul, ← he, inv_smul_smul₀ hz]

variable {n : ℕ}

private def block (u : R → Vec) (l : R → Option (Fin n)) (i : Fin n) : Mat :=
  ∑ r, if l r = some i then outer (u r) else 0

private theorem block_mask (u : R → Vec) (l : R → Option (Fin n)) (i : Fin n) :
    block u l i = ∑ r, outer (if l r = some i then u r else 0) := by
  apply sum_congr rfl
  intro r _
  by_cases hr : l r = some i <;> ext a b <;> simp [hr, outer, vecMulVec_apply]

/-- Each nonzero label uses at least one row. If there are six such labels,
there is no room even for a zero row marked as failure. -/
private theorem slots (l : R → Option (Fin n)) (s : Finset (Fin n))
    (hs : ∀ i ∈ s, ∃ r, l r = some i) :
    s.card ≤ 6 ∧ (s.card = 6 → ∀ r, l r ≠ none) := by
  have hsub : s.image some ⊆ univ.image l := by
    intro b hb
    obtain ⟨i, hi, rfl⟩ := mem_image.mp hb
    obtain ⟨r, hr⟩ := hs i hi
    exact mem_image.mpr ⟨r, mem_univ _, hr⟩
  have hc : (s.image some).card = s.card := card_image_of_injective _ (Option.some_injective _)
  have hu : (univ.image l).card ≤ 6 := card_image_le.trans (by simp [R])
  refine ⟨hc ▸ (card_le_card hsub).trans hu, ?_⟩
  intro h r hr
  have he := eq_of_subset_of_card_le hsub (hu.trans (by rw [hc,h]))
  have hm : none ∈ univ.image l := mem_image.mpr ⟨r, mem_univ _, hr⟩
  rw [← he] at hm
  simp at hm

private theorem failure (u : R → Vec) (l : R → Option (Fin n))
    (hu : ∑ r, outer (u r) = 1) :
    (1 - ∑ i, block u l i).PosSemidef ∧
    ((∀ r, l r ≠ none) → ∑ i, block u l i = 1) := by
  have he : 1 - ∑ i, block u l i = ∑ r, if l r = none then outer (u r) else 0 := by
    unfold block
    rw [← hu, sum_comm, ← sum_sub_distrib]
    apply sum_congr rfl
    intro r _
    cases hr : l r <;> simp
  constructor
  · rw [he]
    refine sum_induction _ PosSemidef (fun _ _ => PosSemidef.add) PosSemidef.zero ?_
    intro r _
    split
    · rw [outer, vecMulVec_eq (Fin 1), ← conjTranspose_replicateCol]
      exact posSemidef_self_mul_conjTranspose _
    · exact PosSemidef.zero
  · intro h
    exact (sub_eq_zero.mp (he.trans (by simp [h]))).symm

private theorem branch (u : R → Vec) (l : R → Option (Fin n))
    (hu : ∑ r, outer (u r) = 1) (v : Fin n → Vec)
    (hn : ∀ i, (trace (outer (v i))).re = 77)
    (hw : ∀ i, ∃ w : ℝ, 0 ≤ w ∧ block u l i = w • outer (v i))
    (bound : ∀ w : Fin n → ℝ, (∀ i, 0 ≤ w i) → (univ.filter (fun i => w i ≠ 0)).card ≤ 6 →
      (1 - ∑ i, w i • outer (v i)).PosSemidef →
      ((univ.filter (fun i => w i ≠ 0)).card = 6 → (∑ i, w i • outer (v i)) = 1) →
      77 * ∑ i, w i ≤ 9/4) : (trace (∑ i, block u l i)).re ≤ 9/4 := by
  choose w hw0 hwe using hw
  have hs : ∀ i ∈ univ.filter (fun i => w i ≠ 0), ∃ r, l r = some i := by
    intro i hi
    by_contra! h
    have hb : block u l i = 0 := by simp [block, h]
    have he := congrArg (fun M : Mat => M.trace.re) ((hwe i).symm.trans hb)
    simp only [trace_smul, Complex.smul_re, smul_eq_mul, hn, trace_zero, Complex.zero_re] at he
    exact (mem_filter.mp hi).2 (by linarith)
  obtain ⟨hcard, hfull⟩ := slots l _ hs
  have hf := failure u l hu
  simp_rw [hwe] at hf ⊢
  have hb := bound w hw0 hcard hf.1 (fun h => hf.2 (hfull h))
  simpa only [trace_sum, Complex.re_sum, trace_smul, Complex.smul_re, smul_eq_mul, hn,
    ← Finset.sum_mul, mul_comm (77 : ℝ)] using hb

private theorem average {Ω : Type} [Fintype Ω] (p : Ω → ℝ) (hp : ∀ z, 0 ≤ p z)
    (hs : ∑ z, p z = 1) (M : Ω → Mat) {q : ℝ}
    (h : ∑ z, p z • M z = q • (1 : Mat))
    (hb : ∀ z, p z ≠ 0 → (trace (M z)).re ≤ 9/4) : q ≤ 3/4 := by
  have he := congrArg (fun A : Mat => A.trace.re) h
  simp only [trace_sum, Complex.re_sum, trace_smul, Complex.smul_re, smul_eq_mul,
    trace_one, Fintype.card_fin, Complex.natCast_re] at he
  have hle : ∑ z, p z * (M z).trace.re ≤ ∑ z, p z * (9/4) := by
    apply sum_le_sum
    intro z _
    by_cases hz : p z = 0
    · simp [hz]
    exact mul_le_mul_of_nonneg_left (hb z hz) (hp z)
  rw [he, ← Finset.sum_mul, hs] at hle
  norm_num at hle
  linarith

/-- A six-ray packing bound with the full-support equality condition controls
all finite mixtures of raw qutrit readouts, including repeated labels. -/
theorem reduce (T : NCV.OptimalXIV.Target 3) (v : Fin T.n → Fin 3 → ℂ)
    (hv : ∀ i, v i ≠ 0)
    (hA : ∀ i, T.A i = (1/231:ℝ) • vecMulVec (v i) (star (v i)))
    (hn : ∀ i, (trace (vecMulVec (v i) (star (v i)))).re = 77)
    (bound : ∀ w : Fin T.n → ℝ, (∀ i, 0 ≤ w i) →
      (Finset.univ.filter (fun i => w i ≠ 0)).card ≤ 6 →
      (1 - ∑ i, w i • vecMulVec (v i) (star (v i))).PosSemidef →
      ((Finset.univ.filter (fun i => w i ≠ 0)).card = 6 →
        (∑ i, w i • vecMulVec (v i) (star (v i))) = 1) → 77 * ∑ i, w i ≤ 9/4)
    {q : ℝ} (hq : q ∈ NCV.OptimalXIV.attainable T) : q ≤ 3/4 := by
  obtain ⟨_, Ω, inst, p, V, l, hp, hs, hV, hsim⟩ := hq
  let u (z : Ω) (r : R) : Vec := star (V z r)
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
  refine average p hp hs (fun z => ∑ i, block (u z) (l z) i) ?_ ?_
  · simp only [Finset.smul_sum]
    rw [sum_comm]
    simp_rw [he, ← Finset.smul_sum, T.total]
  · intro z hz
    refine branch (u z) (l z) (hu z) v hn ?_ bound
    intro i
    rw [block_mask]
    refine rigid p hp (fun y r => if l y r = some i then u y r else 0) (v i) (hv i)
      (c := q * (1/231)) ?_ z hz
    simpa only [block_mask, hA, smul_smul, outer] using he i

end NCV.RowXV
