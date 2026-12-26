import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.FiniteDimensional
import Mathlib.LinearAlgebra.PID
import Mathlib.RingTheory.Artinian.Module

/-!
# Nonvanishing traces along cyclic lifts

Over any field of characteristic zero, a matrix of nonzero trace has nonzero
power traces at arbitrarily large multiples of any fixed positive integer.
The proof uses only the stable image of a linear map and the span of its
powers. It does not require diagonalizability or a splitting field.
-/

namespace NCV.TraceX

open LinearMap Module Submodule

variable {K V : Type*} [Field K] [CharZero K] [AddCommGroup V] [Module K V]
  [FiniteDimensional K V]

/-- On the span of the powers of a surjection `g`, right multiplication by
`g` is injective, hence surjective. Thus the identity is a linear combination
of positive powers, whose traces cannot all vanish. -/
private theorem exists_trace_succ_ne_zero [Nontrivial V] (g : End K V)
    (hg : Function.Surjective g) : ∃ j : ℕ, trace K V (g ^ (j + 1)) ≠ 0 := by
  let S := span K (Set.range fun j : ℕ => g ^ j)
  let L := LinearMap.mulRight K g
  have hS : S ≤ S.comap L := by
    apply span_le.mpr
    rintro _ ⟨j, rfl⟩
    change g ^ j * g ∈ S
    exact subset_span ⟨j + 1, pow_succ g j⟩
  have hL : Function.Injective (L.restrict (p := S) (q := S) (fun _ hx => hS hx)) := by
    intro x y hxy
    have h : x.val * g = y.val * g := congrArg Subtype.val hxy
    apply Subtype.ext
    apply LinearMap.ext
    intro v
    obtain ⟨w, rfl⟩ := hg v
    exact DFunLike.congr_fun h w
  have hone : (1 : End K V) ∈ S := subset_span ⟨0, pow_zero g⟩
  obtain ⟨x, hx⟩ := LinearMap.surjective_of_injective hL ⟨1, hone⟩
  have hx' : L x.val = 1 := congrArg Subtype.val hx
  by_contra! hzero
  have hker : S ≤ ker ((trace K V).comp L) := by
    apply span_le.mpr
    rintro _ ⟨j, rfl⟩
    apply mem_ker.mpr
    change trace K V (g ^ j * g) = 0
    rw [← pow_succ, hzero]
  have htrace : trace K V (L x.val) = 0 := mem_ker.mp (hker x.property)
  rw [hx', trace_one] at htrace
  exact (Nat.cast_ne_zero.mpr (finrank_pos (R := K) (M := V)).ne') htrace

/-- A nonzero endomorphism whose image has stabilized admits a positive
power with nonzero trace: restrict to its image, where it is surjective. -/
private theorem exists_trace_succ_ne_zero_of_stable (g : End K V) (hg : g ≠ 0)
    (hs : LinearMap.range (g * g) = LinearMap.range g) :
    ∃ j : ℕ, trace K V (g ^ (j + 1)) ≠ 0 := by
  let P := LinearMap.range g
  haveI : Nontrivial P := Submodule.nontrivial_iff_ne_bot.mpr (mt range_eq_bot.mp hg)
  have hP : ∀ v ∈ P, g v ∈ P := fun v _ => ⟨v, rfl⟩
  have hsurj : Function.Surjective (g.restrict hP) := by
    intro x
    have hx : x.val ∈ LinearMap.range (g * g) := hs.symm ▸ x.property
    obtain ⟨v, hv⟩ := hx
    exact ⟨⟨g v, v, rfl⟩, Subtype.ext hv⟩
  obtain ⟨j, hj⟩ := exists_trace_succ_ne_zero _ hsurj
  have hmem : ∀ v, (g ^ (j + 1)) v ∈ P := by
    intro v
    rw [pow_succ']
    exact ⟨(g ^ j) v, rfl⟩
  rw [Module.End.pow_restrict, trace_restrict_eq_of_forall_mem P _ hmem] at hj
  exact ⟨j, hj⟩

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

omit [CharZero K] in
private theorem trace_toLin (M : Matrix ι ι K) :
    trace K (ι → K) (Matrix.toLinAlgEquiv' M) = M.trace := by
  rw [trace_eq_matrix_trace K (Pi.basisFun K ι), toMatrix_eq_toMatrix']
  exact congrArg Matrix.trace (toMatrix'_toLin' M)

/-- The exponent may be required to be a multiple of any given positive
integer. The lower bound `k₀` is arbitrary. -/
theorem exists_trace_pow_ne_zero_multiple (M : Matrix ι ι K) (hM : M.trace ≠ 0)
    (k₀ m : ℕ) (hm : 0 < m) : ∃ k ≥ k₀, m ∣ k ∧ (M ^ k).trace ≠ 0 := by
  let f := Matrix.toLinAlgEquiv' M
  have hf : trace K (ι → K) f ≠ 0 := (trace_toLin M).trans_ne hM
  obtain ⟨n, hn⟩ := Filter.eventually_atTop.mp f.eventually_iInf_range_pow_eq
  let N := m * (n + k₀ + 1)
  have hN : n + k₀ + 1 ≤ N := Nat.le_mul_of_pos_left _ hm
  have hne : f ^ N ≠ 0 := fun h =>
    hf (LinearMap.isNilpotent_trace_of_isNilpotent ⟨N, h⟩).eq_zero
  have hs : LinearMap.range (f ^ N * f ^ N) = LinearMap.range (f ^ N) := by
    rw [← pow_add]
    exact (hn (N + N) (by omega)).symm.trans (hn N (by omega))
  obtain ⟨j, hj⟩ := exists_trace_succ_ne_zero_of_stable _ hne hs
  refine ⟨N * (j + 1), le_trans (show k₀ ≤ N by omega)
    (Nat.le_mul_of_pos_right N (Nat.succ_pos j)), dvd_mul_of_dvd_left (dvd_mul_right _ _) _, ?_⟩
  rw [← trace_toLin, map_pow, pow_mul]
  exact hj

/-- Nonzero traces recur at arbitrarily large even powers. -/
theorem exists_even_trace_pow_ne_zero (M : Matrix ι ι K) (hM : M.trace ≠ 0)
    (k₀ : ℕ) : ∃ k ≥ k₀, Even k ∧ (M ^ k).trace ≠ 0 := by
  obtain ⟨k, hk, hd, ht⟩ := exists_trace_pow_ne_zero_multiple M hM k₀ 2 (by decide)
  exact ⟨k, hk, even_iff_two_dvd.mpr hd, ht⟩

/-- Nonzero traces recur at arbitrarily large powers. -/
theorem exists_trace_pow_ne_zero (M : Matrix ι ι K) (hM : M.trace ≠ 0)
    (k₀ : ℕ) : ∃ k ≥ k₀, (M ^ k).trace ≠ 0 := by
  obtain ⟨k, hk, _, ht⟩ := exists_even_trace_pow_ne_zero M hM k₀
  exact ⟨k, hk, ht⟩

end NCV.TraceX
