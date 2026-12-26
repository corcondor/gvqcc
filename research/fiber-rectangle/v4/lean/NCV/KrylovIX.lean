import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
import Mathlib.LinearAlgebra.Matrix.FiniteDimensional
import Mathlib.LinearAlgebra.LinearIndependent.Lemmas
import Mathlib.RingTheory.PowerBasis

/-!
# Initial skew messages from one sequence of matrix powers

Cayley–Hamilton reduces every exponent to the first `q` powers, starting at
zero. The constant term contributes nothing after multiplication on the right
by a symmetric matrix and antisymmetrization. In the next dimension, a
rank-one right factor built from a cyclic vector gives independent messages.
-/

noncomputable section
namespace NCV.KrylovIX

open Matrix Module Polynomial Submodule

variable {K α : Type*} [Field K] [Fintype α] [DecidableEq α]

/-- Antisymmetrize after multiplying by the common right factor. -/
def skewRight (N : Matrix α α K) : Matrix α α K →ₗ[K] Matrix α α K where
  toFun X := X * N - (X * N)ᵀ
  map_add' X Y := by rw [add_mul, transpose_add, add_sub_add_comm]
  map_smul' a X := by rw [Matrix.smul_mul, transpose_smul, smul_sub]; rfl

/-- Reduction modulo the characteristic polynomial, including the empty matrix. -/
theorem pow_mem_span (M : Matrix α α K) (j : ℕ) :
    M ^ j ∈ span K (Set.range fun i : Fin (Fintype.card α) => M ^ (i : ℕ)) := by
  apply PowerBasis.mem_span_pow'.mpr
  refine ⟨X ^ j %ₘ M.charpoly, ?_, M.pow_eq_aeval_mod_charpoly j⟩
  rw [← M.charpoly_degree_eq_dim]
  exact degree_modByMonic_lt _ M.charpoly_monic

section Reduction

variable {V : Type*} [AddCommGroup V] [Module K V]

/-- The positive powers below the matrix size suffice after any linear map
which kills the identity. The map can output all slices at once. -/
theorem map_pow_mem_span (M : Matrix α α K) (L : Matrix α α K →ₗ[K] V)
    (hL : L 1 = 0) (j : ℕ) :
    L (M ^ j) ∈ span K (Set.range fun i : Fin (Fintype.card α - 1) =>
      L (M ^ (i.val + 1))) := by
  let S := span K (Set.range fun i : Fin (Fintype.card α - 1) => L (M ^ (i.val + 1)))
  change M ^ j ∈ S.comap L
  refine (span_le.mpr ?_) (pow_mem_span M j)
  rintro _ ⟨⟨_ | i, hi⟩, rfl⟩
  · change L (M ^ 0) ∈ S
    simp [hL]
  · exact subset_span (Set.mem_range_self (f := fun k : Fin (Fintype.card α - 1) =>
      L (M ^ (k.val + 1))) ⟨i, by omega⟩)

/-- The bound holds for any choice of exponents, even the whole infinite sequence. -/
theorem finrank_map_pow_le {ι : Type*} (M : Matrix α α K) (L : Matrix α α K →ₗ[K] V)
    (hL : L 1 = 0) (e : ι → ℕ) :
    finrank K (span K (Set.range fun i => L (M ^ e i))) ≤ Fintype.card α - 1 := by
  let b := fun i : Fin (Fintype.card α - 1) => L (M ^ (i.val + 1))
  have h : span K (Set.range fun i => L (M ^ e i)) ≤ span K (Set.range b) := by
    apply span_le.mpr
    rintro _ ⟨i, rfl⟩
    exact map_pow_mem_span M L hL (e i)
  letI := Module.Finite.span_of_finite K (Set.finite_range b)
  exact (Submodule.finrank_mono h).trans ((finrank_range_le_card b).trans_eq (Fintype.card_fin _))

end Reduction

/-- Two-terminal version with a single symmetric factor. -/
theorem finrank_skew_pow_le {ι : Type*} (M N : Matrix α α K) (hN : Nᵀ = N) (e : ι → ℕ) :
    finrank K (span K (Set.range fun i => M ^ e i * N - (M ^ e i * N)ᵀ)) ≤
      Fintype.card α - 1 :=
  finrank_map_pow_le M (skewRight N) (by simp [skewRight, hN]) e

/-- Three-terminal version: the exponents index whole tensors, not individual
slices. No finiteness or size bound on the third index `S` is needed. -/
theorem finrank_skew_family_le {ι S : Type*} (M : Matrix α α K) (N : S → Matrix α α K)
    (hN : ∀ g, (N g)ᵀ = N g) (e : ι → ℕ) :
    finrank K (span K (Set.range fun i g => M ^ e i * N g - (M ^ e i * N g)ᵀ)) ≤
      Fintype.card α - 1 := by
  let L : Matrix α α K →ₗ[K] (S → Matrix α α K) := LinearMap.pi fun g => skewRight (N g)
  have hL : L 1 = 0 := by
    funext g
    change 1 * N g - (1 * N g)ᵀ = 0
    rw [one_mul, hN, sub_self]
  exact finrank_map_pow_le M L hL e

/-- The linear map taking `x` to the alternating part of `x vᵀ`. -/
def wedge (v : α → K) : (α → K) →ₗ[K] Matrix α α K where
  toFun x := vecMulVec x v - (vecMulVec x v)ᵀ
  map_add' x y := by
    ext i j
    simp only [sub_apply, transpose_apply, vecMulVec_apply, Pi.add_apply, add_apply,
      add_mul, add_sub_add_comm]
  map_smul' a x := by
    ext i j
    simp only [sub_apply, transpose_apply, vecMulVec_apply, Pi.smul_apply, Matrix.smul_apply,
      smul_eq_mul, RingHom.id_apply, mul_sub, mul_assoc]

omit [Fintype α] [DecidableEq α] in
/-- Testing against one nonzero coordinate of `v` recovers every entry of `x`
up to the same scalar multiple of `v`. -/
theorem ker_wedge_le (v : α → K) (hv : v ≠ 0) :
    LinearMap.ker (wedge v) ≤ span K {v} := by
  obtain ⟨i, hi⟩ := Function.ne_iff.mp hv
  change v i ≠ 0 at hi
  intro x hx
  have h := LinearMap.mem_ker.mp hx
  refine mem_span_singleton.mpr ⟨x i / v i, ?_⟩
  funext j
  have hij : x i * v j - x j * v i = 0 := congrArg (fun A : Matrix α α K => A i j) h
  change x i / v i * v j = x j
  rw [div_mul_eq_mul_div, div_eq_iff hi, sub_eq_zero.mp hij]

omit [DecidableEq α] in
lemma mul_outer (M : Matrix α α K) (v : α → K) :
    M * vecMulVec v v = vecMulVec (M *ᵥ v) v := by
  ext i j
  simp only [mul_apply, vecMulVec_apply, mulVec, dotProduct, Finset.sum_mul, mul_assoc]

/-- If `v, Mv, …, M^q v` are independent (a cyclic vector in dimension `q+1`),
then the `q` positive powers through `q` have independent skew parts for `N = vvᵀ`. -/
theorem linearIndependent_skew_pow {q : ℕ} (M : Matrix α α K) (v : α → K)
    (h : LinearIndependent K (fun i : Fin (q + 1) => M ^ i.val *ᵥ v)) :
    LinearIndependent K (fun i : Fin q =>
      M ^ (i.val + 1) * vecMulVec v v - (M ^ (i.val + 1) * vecMulVec v v)ᵀ) := by
  let w := fun i : Fin q => M ^ (i.val + 1) *ᵥ v
  obtain ⟨hw, hv⟩ := linearIndependent_fin_succ.mp h
  change LinearIndependent K w at hw
  change M ^ 0 *ᵥ v ∉ span K (Set.range w) at hv
  rw [pow_zero, one_mulVec] at hv
  have hv0 : v ≠ 0 := by simpa using h.ne_zero 0
  have hd := (Submodule.disjoint_span_singleton_of_not_mem hv).mono_right (ker_wedge_le v hv0)
  simp_rw [mul_outer]
  exact hw.map (f := wedge v) hd

/-- Independence in a single nonzero rank-one slice already witnesses
independence of the whole three-terminal family. The other slices are arbitrary. -/
theorem linearIndependent_skew_family {q : ℕ} {S : Type*} (M : Matrix α α K)
    (N : S → Matrix α α K) (v : α → K)
    (h : LinearIndependent K (fun i : Fin (q + 1) => M ^ i.val *ᵥ v))
    (g : S) (c : K) (hc : c ≠ 0) (hg : N g = c • vecMulVec v v) :
    LinearIndependent K (fun i : Fin q => fun u =>
      M ^ (i.val + 1) * N u - (M ^ (i.val + 1) * N u)ᵀ) := by
  let ev : (S → Matrix α α K) →ₗ[K] Matrix α α K := LinearMap.proj g
  apply LinearIndependent.of_comp (c⁻¹ • ev)
  simp only [Function.comp_def, LinearMap.smul_apply, ev, LinearMap.proj_apply,
    hg, Matrix.mul_smul, transpose_smul, ← smul_sub, inv_smul_smul₀ hc]
  exact linearIndependent_skew_pow M v h

section Star

variable {S : Type*}

/-- The common right factor of the three-arm star, with third terminal fixed at `g`.
The center has weight `h`; the first two arms share `X` and the third uses `Y`. -/
def starSlice (X : Matrix α α K) (Y : Matrix S α K) (h : α → K) (g : S) : Matrix α α K :=
  X * diagonal (fun x => Y g x * h x) * Xᵀ

lemma starSlice_symmetric (X : Matrix α α K) (Y : Matrix S α K) (h : α → K) (g : S) :
    (starSlice X Y h g)ᵀ = starSlice X Y h g := by
  simp only [starSlice, transpose_mul, transpose_transpose, diagonal_transpose, Matrix.mul_assoc]

/-- Entry formula with the first arm extended by `j` copies of the transfer `M`. -/
theorem star_entry (M X : Matrix α α K) (Y : Matrix S α K) (h : α → K)
    (j : ℕ) (g : S) (a b : α) :
    (M ^ j * starSlice X Y h g) a b =
      ∑ x, (M ^ j * X) a x * X b x * Y g x * h x := by
  rw [starSlice, ← Matrix.mul_assoc, ← Matrix.mul_assoc, Matrix.mul_apply]
  apply Finset.sum_congr rfl
  intro x _
  rw [Matrix.mul_diagonal, transpose_apply]
  ac_rfl

/-- The initial star messages satisfy the low-dimensional bound for all arms and weights. -/
theorem finrank_star_le {ι : Type*} (M X : Matrix α α K) (Y : Matrix S α K)
    (h : α → K) (e : ι → ℕ) :
    finrank K (span K (Set.range fun i g =>
      M ^ e i * starSlice X Y h g - (M ^ e i * starSlice X Y h g)ᵀ)) ≤ Fintype.card α - 1 :=
  finrank_skew_family_le M _ (starSlice_symmetric X Y h) e

/-- An ideal rank-one arm supported on a single center color witnesses independence
in the next dimension, provided the third arm sees that color with nonzero weight. -/
theorem linearIndependent_star {q : ℕ} (M : Matrix α α K) (v : α → K)
    (hv : LinearIndependent K (fun i : Fin (q + 1) => M ^ i.val *ᵥ v))
    (Y : Matrix S α K) (h : α → K) (g : S) (x : α) (hx : Y g x * h x ≠ 0) :
    let N := starSlice (vecMulVec v (Pi.single x 1)) Y h
    LinearIndependent K (fun i : Fin q => fun u =>
      M ^ (i.val + 1) * N u - (M ^ (i.val + 1) * N u)ᵀ) := by
  apply linearIndependent_skew_family M _ v hv g _ hx
  ext a b
  rw [starSlice, Matrix.mul_apply]
  simp only [Matrix.mul_diagonal, transpose_apply, vecMulVec_apply, Pi.single_apply,
    Matrix.smul_apply, smul_eq_mul]
  rw [Finset.sum_eq_single x]
  · simp only [if_true, mul_one]
    ac_rfl
  · intro y _ hy
    simp [hy]
  · simp

end Star
end NCV.KrylovIX
