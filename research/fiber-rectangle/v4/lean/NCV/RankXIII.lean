import Mathlib.Data.Matrix.Rank
import Mathlib.Data.Complex.BigOperators
import Mathlib.Tactic.Ring
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.LinearAlgebra.Trace

/-!
# Exact reconstruction through a finite quantum memory

A pure bipartite state is represented by its coefficient matrix; its Schmidt
rank is the matrix rank. The branch matrices need not share either factor.
No trace preservation or normalization is assumed.
-/

noncomputable section
namespace NCV.RankXIII

open Matrix ComplexConjugate

variable {I : Type*} [Fintype I] {m n k : ℕ}

/-- The unnormalized projector `vec(A) vec(A)†`, with pair indices. -/
def projector (A : Matrix (Fin m) (Fin n) ℂ) :
    Matrix (Fin m × Fin n) (Fin m × Fin n) ℂ :=
  Matrix.of fun p q => A p.1 p.2 * conj (A q.1 q.2)

private theorem zero_of_gram_zero (z : I → ℂ) (h : ∑ i, z i * conj (z i) = 0)
    (i : I) : z i = 0 := by
  have hr := congrArg Complex.re h
  simp only [Complex.re_sum, Complex.mul_conj, Complex.ofReal_re, Complex.zero_re] at hr
  exact Complex.normSq_eq_zero.mp
    ((Finset.sum_eq_zero_iff_of_nonneg (fun j _ => Complex.normSq_nonneg (z j))).mp hr i
      (Finset.mem_univ i))

/-- A pure output forces every branch to be parallel to the same target.
The pivot can be any nonzero entry of the target. -/
theorem branch_parallel (K : I → Matrix (Fin m) (Fin n) ℂ)
    (T : Matrix (Fin m) (Fin n) ℂ) {c : ℝ}
    (h : ∑ i, projector (K i) = (c : ℂ) • projector T)
    (a : Fin m) (b : Fin n) (ht : T a b ≠ 0) (i : I) :
    K i = (K i a b / T a b) • T := by
  have entry (x : Fin m) (y : Fin n) (u : Fin m) (v : Fin n) :
      ∑ j, K j x y * conj (K j u v) = c * (T x y * conj (T u v)) := by
    simpa [Matrix.sum_apply, projector] using congrArg (fun A => A (x,y) (u,v)) h
  ext x y
  let r := T x y / T a b
  have hr : r * T a b = T x y := div_mul_cancel₀ _ ht
  let z (j : I) := K j x y - r * K j a b
  have orth (u : Fin m) (v : Fin n) : ∑ j, z j * conj (K j u v) = 0 := by
    simp only [z, sub_mul, mul_assoc, Finset.sum_sub_distrib, ← Finset.mul_sum, entry]
    rw [← hr]
    ring
  have hz : ∑ j, z j * conj (z j) = 0 := by
    calc
      _ = (∑ j, z j * conj (K j x y)) - (∑ j, z j * conj (K j a b)) * conj r := by
        rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl
        intro j _
        simp only [z, map_sub, map_mul]
        ring
      _ = 0 := by rw [orth, orth, zero_mul, sub_zero]
  have hi : K i x y = r * K i a b := sub_eq_zero.mp (zero_of_gram_zero z hz i)
  rw [Matrix.smul_apply, smul_eq_mul, hi]
  unfold r
  ring

/-- Exact reconstruction of any nonzero multiple of a pure target through
width `k` bounds the target's Schmidt rank, even with many outcomes. -/
theorem target_rank_le (K : I → Matrix (Fin m) (Fin n) ℂ)
    (T : Matrix (Fin m) (Fin n) ℂ) {c : ℝ} (hc : 0 < c)
    (h : ∑ i, projector (K i) = (c : ℂ) • projector T)
    (hf : ∀ i, ∃ (L : Matrix (Fin m) (Fin k) ℂ) (R : Matrix (Fin k) (Fin n) ℂ),
      K i = L * R) : T.rank ≤ k := by
  by_cases ht : T = 0
  · simp [ht]
  obtain ⟨a,b,hab⟩ : ∃ a b, T a b ≠ 0 := by
    by_contra! hn
    exact ht (Matrix.ext hn)
  obtain ⟨i, hi⟩ : ∃ i, K i a b ≠ 0 := by
    by_contra! hn
    have he := congrArg (fun A => A (a,b) (a,b)) h
    simp [Matrix.sum_apply, projector, hn, hc.ne', hab] at he
  obtain ⟨L,R,hLR⟩ := hf i
  have he : (K i a b / T a b)⁻¹ • L * R = T := by
    rw [Matrix.smul_mul, ← hLR]
    exact (congrArg ((K i a b / T a b)⁻¹ • ·) (branch_parallel K T h a b hab i)).trans
      (inv_smul_smul₀ (div_ne_zero hi hab) T)
  rw [← he]
  exact (Matrix.rank_mul_le_left _ R).trans (Matrix.rank_le_width _)

/-- In particular, exact reconstruction on a maximally entangled input
requires memory dimension at least the full input dimension. -/
theorem identity_width (K : I → Matrix (Fin n) (Fin n) ℂ) {c : ℝ} (hc : 0 < c)
    (h : ∑ i, projector (K i) = (c : ℂ) • projector 1)
    (hf : ∀ i, ∃ (L : Matrix (Fin n) (Fin k) ℂ) (R : Matrix (Fin k) (Fin n) ℂ),
      K i = L * R) : n ≤ k := by
  simpa using target_rank_le K 1 hc h hf

/-- Squared Hilbert–Schmidt norm in coordinates. -/
def hsSq (A : Matrix (Fin n) (Fin n) ℂ) : ℝ := ∑ j, ∑ i, ‖A i j‖ ^ 2

private theorem trace_hs (P : Matrix (Fin n) (Fin n) ℂ) :
    (Pᴴ * P).trace.re = hsSq P := by
  simp only [hsSq, Matrix.trace, Matrix.diag_apply, Matrix.mul_apply,
    Matrix.conjTranspose_apply, Complex.star_def, Complex.re_sum, Complex.sq_norm]
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro i _
  rw [mul_comm, Complex.mul_conj, Complex.ofReal_re]

private theorem trace_cauchy (P A : Matrix (Fin n) (Fin n) ℂ) :
    ‖(Pᴴ * A).trace‖ ^ 2 ≤ hsSq P * hsSq A := by
  let f (q : Fin n × Fin n) := P q.2 q.1
  let g (q : Fin n × Fin n) := A q.2 q.1
  have ht : (Pᴴ * A).trace = ∑ q, conj (f q) * g q := by
    simp [Matrix.trace, Matrix.mul_apply, Fintype.sum_prod_type, f, g]
  rw [ht]
  calc
    _ ≤ (∑ q, ‖conj (f q) * g q‖) ^ 2 :=
      pow_le_pow_left₀ (norm_nonneg _) (norm_sum_le _ _) _
    _ = (∑ q, ‖f q‖ * ‖g q‖) ^ 2 := by simp [norm_mul]
    _ ≤ (∑ q, ‖f q‖ ^ 2) * ∑ q, ‖g q‖ ^ 2 :=
      Finset.sum_mul_sq_le_sq_mul_sq _ _ _
    _ = _ := by simp only [Fintype.sum_prod_type, f, g, hsSq]

/-- The orthogonal projection onto the column space fixes `A` and has
squared Hilbert–Schmidt norm exactly the rank. -/
private theorem range_projection (A : Matrix (Fin n) (Fin n) ℂ) :
    ∃ P : Matrix (Fin n) (Fin n) ℂ, Pᴴ * A = A ∧ hsSq P = A.rank := by
  let e := EuclideanSpace.basisFun (Fin n) ℂ
  let b := e.toBasis
  let f := Matrix.toLin b b A
  let U := LinearMap.range f
  let p := (U.subtypeL.comp U.orthogonalProjection).toLinearMap
  have hp : LinearMap.IsProj U p :=
    ⟨fun x => (U.orthogonalProjection x).property,
      fun _ hx => Submodule.orthogonalProjection_eq_self_iff.mpr hx⟩
  have hs : LinearMap.adjoint p = p :=
    ((LinearMap.eq_adjoint_iff p p).mpr U.orthogonalProjection_isSymmetric).symm
  let P := LinearMap.toMatrix b b p
  have hP : Pᴴ = P := (LinearMap.toMatrix_adjoint e e p).symm.trans
    (congrArg (LinearMap.toMatrix b b) hs)
  have hpP : p.comp p = p := LinearMap.ext fun x => hp.map_id _ (hp.map_mem x)
  have hpf : p.comp f = f := LinearMap.ext fun x => hp.map_id _ ⟨x, rfl⟩
  have hf : LinearMap.toMatrix b b f = A := LinearMap.toMatrix_toLin b b A
  refine ⟨P, ?_, ?_⟩
  · rw [hP]
    calc
      _ = P * LinearMap.toMatrix b b f := by rw [hf]
      _ = LinearMap.toMatrix b b (p.comp f) := (LinearMap.toMatrix_comp b b b p f).symm
      _ = A := by rw [hpf, hf]
  · have hPP : P * P = P := (LinearMap.toMatrix_comp b b b p p).symm.trans
      (congrArg (LinearMap.toMatrix b b) hpP)
    rw [← trace_hs, hP, hPP, Matrix.rank_eq_finrank_range_toLin A b b]
    unfold P
    rw [← LinearMap.trace_eq_matrix_trace, hp.trace, Complex.natCast_re]

/-- Sharp one-branch overlap bound, including the zero matrix. -/
theorem trace_sq_le_rank_mul_hsSq (A : Matrix (Fin n) (Fin n) ℂ) :
    ‖A.trace‖ ^ 2 ≤ A.rank * hsSq A := by
  obtain ⟨P, hPA, hP⟩ := range_projection A
  simpa only [hPA, hP] using trace_cauchy P A

/-- Unnormalized entanglement-fidelity bound for a finite family of
branches each factoring through dimension `k`. -/
theorem fidelity_bound (K : I → Matrix (Fin n) (Fin n) ℂ)
    (hf : ∀ i, ∃ (L : Matrix (Fin n) (Fin k) ℂ) (R : Matrix (Fin k) (Fin n) ℂ),
      K i = L * R) :
    ∑ i, ‖(K i).trace‖ ^ 2 ≤ (k : ℝ) * ∑ i, hsSq (K i) := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  refine (trace_sq_le_rank_mul_hsSq (K i)).trans (mul_le_mul_of_nonneg_right ?_ ?_)
  · obtain ⟨L,R,hLR⟩ := hf i
    rw [hLR]
    exact Nat.cast_le.mpr ((Matrix.rank_mul_le_left L R).trans L.rank_le_width)
  · exact Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

/-- With trace preservation, the normalized entanglement fidelity is at most `k/n`. -/
theorem normalized_fidelity_bound (K : I → Matrix (Fin n) (Fin n) ℂ) (hn : 0 < n)
    (htp : ∑ i, (K i)ᴴ * K i = 1)
    (hf : ∀ i, ∃ (L : Matrix (Fin n) (Fin k) ℂ) (R : Matrix (Fin k) (Fin n) ℂ),
      K i = L * R) :
    (∑ i, ‖(K i).trace‖ ^ 2) / (n : ℝ) ^ 2 ≤ (k : ℝ) / n := by
  have ht : ∑ i, hsSq (K i) = (n : ℝ) := by
    simpa only [Matrix.trace_sum, Complex.re_sum, trace_hs, Matrix.trace_one,
      Fintype.card_fin, Complex.natCast_re] using congrArg (fun A => A.trace.re) htp
  have h := fidelity_bound K hf
  rw [ht] at h
  have hn' : 0 < (n : ℝ) := Nat.cast_pos.mpr hn
  rw [sq, div_mul_eq_div_div]
  exact div_le_div_of_nonneg_right ((div_le_iff₀ hn').mpr h) hn'.le

end NCV.RankXIII
