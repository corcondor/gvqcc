import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Ring

/-!
# Finite open–closed Cardy identity

The finite direct sum of matrix algebras is represented as a dependent product,
with pointwise multiplication. Traces and adjoints use the complex **bilinear**
Frobenius pairings, not Hermitian pairings. Multiplicities can be arbitrary
nonzero complex weights (in particular, positive integral multiplicities).
-/

noncomputable section

namespace NCV.CardyXII

open Matrix

variable {I : Type*}

/-- Block matrices with possibly different block sizes. -/
abbrev OpenAlg (d : I → ℕ) := ∀ i, Matrix (Fin (d i)) (Fin (d i)) ℂ

/-- Coordinates on the center, one scalar per block. -/
abbrev ClosedAlg (I : Type*) := I → ℂ

variable (d : I → ℕ) (m : I → ℂ)

/-- Central scalar action as a unital algebra map. -/
def iota : ClosedAlg I →ₐ[ℂ] OpenAlg d where
  toFun z i := z i • (1 : Matrix (Fin (d i)) (Fin (d i)) ℂ)
  map_one' := by funext i; simp
  map_zero' := by funext i; simp
  map_add' := by intro x y; funext i; simp [add_smul]
  map_mul' := by intro x y; funext i; simp [Matrix.smul_mul, smul_smul, mul_comm]
  commutes' := by intro r; funext i; simp [Algebra.algebraMap_eq_smul_one]

@[simp] theorem iota_apply (z : ClosedAlg I) (i : I) : iota d z i = z i • 1 := rfl

/-- Boundary-to-bulk map, taking normalized traces. -/
def iotaStar : OpenAlg d →ₗ[ℂ] ClosedAlg I where
  toFun A i := trace (A i) / m i
  map_add' := by intro A B; funext i; simp [add_div]
  map_smul' := by intro c A; funext i; simp [mul_div_assoc]

@[simp] theorem iotaStar_apply (A : OpenAlg d) (i : I) :
    iotaStar d m A i = trace (A i) / m i := rfl

variable {d}

theorem iota_central (z : ClosedAlg I) (A : OpenAlg d) : iota d z * A = A * iota d z := by
  funext i
  simp [Matrix.smul_mul, Matrix.mul_smul]

section Traces
variable [Fintype I]

/-- Open Frobenius functional. -/
def epsA : OpenAlg d →ₗ[ℂ] ℂ where
  toFun A := ∑ i, m i * trace (A i)
  map_add' := by intro A B; simp [mul_add, Finset.sum_add_distrib]
  map_smul' := by intro r A; simp [Finset.mul_sum, mul_left_comm]

theorem epsA_apply (A : OpenAlg d) : epsA m A = ∑ i, m i * trace (A i) := rfl

/-- Closed functional with unspecified weights. -/
def weightedSum (w : ClosedAlg I) : ClosedAlg I →ₗ[ℂ] ℂ where
  toFun z := ∑ i, w i * z i
  map_add' := by intro x y; simp [mul_add, Finset.sum_add_distrib]
  map_smul' := by intro r z; simp [Finset.mul_sum, mul_left_comm]

theorem weightedSum_apply (w z : ClosedAlg I) : weightedSum w z = ∑ i, w i * z i := rfl

/-- Closed Frobenius functional. -/
def epsZ : ClosedAlg I →ₗ[ℂ] ℂ := weightedSum (fun i => m i ^ 2)

theorem epsZ_apply (z : ClosedAlg I) : epsZ m z = ∑ i, m i ^ 2 * z i := rfl

theorem epsA_cyclic (A B : OpenAlg d) : epsA m (A * B) = epsA m (B * A) := by
  apply Finset.sum_congr rfl
  intro i _
  exact congrArg (m i * ·) (trace_mul_comm (A i) (B i))

/-- Adjointness with respect to the two Frobenius pairings. -/
theorem trace_adjoint (hm : ∀ i, m i ≠ 0) (z : ClosedAlg I) (A : OpenAlg d) :
    epsA m (iota d z * A) = epsZ m (z * iotaStar d m A) := by
  apply Finset.sum_congr rfl
  intro i _
  simp only [Pi.mul_apply, iota_apply, Matrix.smul_mul, one_mul, trace_smul,
    smul_eq_mul, iotaStar_apply]
  calc
    _ = m i * (z i * (m i * (trace (A i) / m i))) := by rw [mul_div_cancel₀ _ (hm i)]
    _ = _ := by ring

end Traces

/-- The unweighted double cut on a single block. -/
theorem matrix_double_cut {n : ℕ} (A : Matrix (Fin n) (Fin n) ℂ) :
    (∑ j, ∑ k, stdBasisMatrix j k (1 : ℂ) * A * stdBasisMatrix k j (1 : ℂ)) =
      trace A • (1 : Matrix (Fin n) (Fin n) ℂ) := by
  ext a b
  simp only [Matrix.sum_apply, StdBasisMatrix.stdBasisMatrix_mul_mul_stdBasisMatrix,
    one_mul, mul_one, Matrix.smul_apply, smul_eq_mul]
  rw [Finset.sum_eq_single a]
  · by_cases h : a = b
    · subst b; simp [trace]
    · simp [h]
  · intro j _ h; simp [h]
  · simp

variable [DecidableEq I]

/-- Primitive closed idempotent selecting one block. -/
def projection (i : I) : ClosedAlg I := Pi.single i 1

@[simp] theorem projection_apply (i l : I) : projection i l = if l = i then 1 else 0 :=
  Pi.single_apply _ _ _

@[simp] theorem projection_sq (i : I) : projection i * projection i = projection i := by
  funext l
  by_cases h : l = i <;> simp [h]

/-- The `(j,k)` matrix unit supported on the `i`th block. -/
def matrixUnit (d : I → ℕ) (i : I) (j k : Fin (d i)) : OpenAlg d :=
  Pi.single i (stdBasisMatrix j k (1 : ℂ))

@[simp] theorem matrixUnit_same (i : I) (j k : Fin (d i)) :
    matrixUnit d i j k i = stdBasisMatrix j k (1 : ℂ) := Pi.single_eq_same _ _

@[simp] theorem matrixUnit_other {i l : I} (h : l ≠ i) (j k : Fin (d i)) :
    matrixUnit d i j k l = 0 := Pi.single_eq_of_ne h _

/-- No additional central elements occur beyond block scalars. -/
theorem mem_range_iota_iff (A : OpenAlg d) :
    A ∈ Set.range (iota d) ↔ ∀ B : OpenAlg d, B * A = A * B := by
  constructor
  · rintro ⟨z, rfl⟩ B
    exact (iota_central z B).symm
  intro h
  have hblock (i : I) : A i ∈ Set.range (scalar (Fin (d i))) := by
    apply mem_range_scalar_of_commute_stdBasisMatrix
    intro j k _
    simpa only [Pi.mul_apply, matrixUnit_same] using congrFun (h (matrixUnit d i j k)) i
  choose z hz using hblock
  refine ⟨z, ?_⟩
  funext i
  rw [← hz i, iota_apply, scalar_apply]
  ext a b
  by_cases h : a = b <;> simp [diagonal_apply, one_apply, h]

omit [DecidableEq I] in
/-- A zero-dimensional summand would make its scalar invisible. -/
theorem iota_injective (hd : ∀ i, 0 < d i) : Function.Injective (iota d) := by
  intro x y h
  funext i
  let j : Fin (d i) := ⟨0, hd i⟩
  simpa using congrArg (fun A : OpenAlg d => A i j j) h

variable [Fintype I]

/-- A transposed matrix unit tests a single entry in the open pairing. -/
theorem epsA_matrixUnit_mul (A : OpenAlg d) (i : I) (j k : Fin (d i)) :
    epsA m (matrixUnit d i k j * A) = m i * A i j k := by
  rw [epsA_apply, Finset.sum_eq_single i]
  · simp only [Pi.mul_apply, matrixUnit_same, trace, diag_apply]
    rw [Finset.sum_eq_single k]
    · simp
    · intro l _ h; simp [h]
    · simp
  · intro l _ h; simp [h]
  · simp

/-- The dual of `E^i_{jk}` for the open trace is `E^i_{kj} / m_i`. -/
theorem open_dual (hm : ∀ i, m i ≠ 0) (A : OpenAlg d) (i : I) (j k : Fin (d i)) :
    epsA m (((m i)⁻¹ • matrixUnit d i k j) * A) = A i j k := by
  rw [smul_mul_assoc, map_smul, epsA_matrixUnit_mul, smul_eq_mul, inv_mul_cancel_left₀ (hm i)]

theorem epsA_nondegenerate (hm : ∀ i, m i ≠ 0) (A : OpenAlg d)
    (h : ∀ B : OpenAlg d, epsA m (B * A) = 0) : A = 0 := by
  funext i
  ext j k
  rw [← open_dual m hm A i j k, h]
  rfl

/-- Sum over a matrix-unit basis and its trace-dual, the open double cut. -/
def doubleCut (m : I → ℂ) (A : OpenAlg d) : OpenAlg d :=
  ∑ i, ∑ j : Fin (d i), ∑ k : Fin (d i),
    (m i)⁻¹ • (matrixUnit d i j k * A * matrixUnit d i k j)

/-- Cardy: closing then reopening is exactly the open double cut. -/
theorem cardy (A : OpenAlg d) : iota d (iotaStar d m A) = doubleCut m A := by
  funext i
  unfold doubleCut
  rw [Finset.sum_apply, Finset.sum_eq_single i]
  · simp only [Finset.sum_apply, Pi.smul_apply, Pi.mul_apply, matrixUnit_same,
      ← Finset.smul_sum, matrix_double_cut, iota_apply, iotaStar_apply, smul_smul]
    rw [div_eq_inv_mul]
  · intro l _ h
    simp [Finset.sum_apply, h.symm]
  · simp

theorem weightedSum_projection_mul (w z : ClosedAlg I) (i : I) :
    weightedSum w (projection i * z) = w i * z i := by
  rw [weightedSum_apply, Finset.sum_eq_single i]
  · simp
  · intro l _ h; simp [h]
  · simp

/-- Closed trace-dual coordinate vectors. -/
theorem closed_dual (hm : ∀ i, m i ≠ 0) (z : ClosedAlg I) (i : I) :
    epsZ m (((m i ^ 2)⁻¹ • projection i) * z) = z i := by
  rw [smul_mul_assoc, map_smul, epsZ, weightedSum_projection_mul, smul_eq_mul,
    inv_mul_cancel_left₀ (pow_ne_zero 2 (hm i))]

theorem epsZ_nondegenerate (hm : ∀ i, m i ≠ 0) (z : ClosedAlg I)
    (h : ∀ w : ClosedAlg I, epsZ m (w * z) = 0) : z = 0 := by
  funext i
  rw [← closed_dual m hm z i, h]
  rfl

/-- For positive block sizes, Cardy and adjointness together force both the
boundary-to-bulk map and the squared closed weights. No ansatz on `f` is needed. -/
theorem cardy_unique (hd : ∀ i, 0 < d i) (hm : ∀ i, m i ≠ 0)
    (w : ClosedAlg I) (f : OpenAlg d → ClosedAlg I)
    (hadj : ∀ z A, epsA m (iota d z * A) = weightedSum w (z * f A))
    (hcut : ∀ A, iota d (f A) = doubleCut m A) :
    f = iotaStar d m ∧ w = fun i => m i ^ 2 := by
  have hf : f = iotaStar d m := funext fun A =>
    iota_injective hd ((hcut A).trans (cardy m A).symm)
  refine ⟨hf, ?_⟩
  funext i
  let j : Fin (d i) := ⟨0, hd i⟩
  let A := matrixUnit d i j j
  have h := (hadj (projection i) A).symm.trans (trace_adjoint m hm (projection i) A)
  rw [hf, epsZ, weightedSum_projection_mul, weightedSum_projection_mul] at h
  apply mul_right_cancel₀ _ h
  simp [A, hm i]

/-- The closed handle is the product of the two legs of the inverse pairing. -/
def handle (m : I → ℂ) : ClosedAlg I :=
  ∑ i, projection i * ((m i ^ 2)⁻¹ • projection i)

theorem handle_apply (i : I) : handle m i = (m i ^ 2)⁻¹ := by
  rw [handle, Finset.sum_apply, Finset.sum_eq_single i]
  · simp
  · intro l _ h; simp [h.symm]
  · simp

theorem handle_pow_apply (g : ℕ) (i : I) : (handle m ^ g) i = (m i ^ (2 * g))⁻¹ := by
  rw [Pi.pow_apply, handle_apply, inv_pow, pow_mul]

private theorem handle_weight (hm : ∀ i, m i ≠ 0) (g : ℕ) (i : I) :
    m i ^ 2 * (handle m ^ g) i = m i ^ (2 - 2 * (g : ℤ)) := by
  rw [handle_pow_apply, ← div_eq_mul_inv, zpow_sub₀ (hm i)]
  norm_cast

/-- Evaluation of a closed genus-`g` surface with an arbitrary insertion. -/
theorem genus_insertion (hm : ∀ i, m i ≠ 0) (g : ℕ) (z : ClosedAlg I) :
    epsZ m (z * handle m ^ g) = ∑ i, z i * m i ^ (2 - 2 * (g : ℤ)) := by
  rw [epsZ_apply]
  apply Finset.sum_congr rfl
  intro i _
  rw [Pi.mul_apply, mul_left_comm, handle_weight m hm]

/-- The closed genus sum uses integer exponents, including negative ones. -/
theorem genus_sum (hm : ∀ i, m i ≠ 0) (g : ℕ) :
    epsZ m (handle m ^ g) = ∑ i, m i ^ (2 - 2 * (g : ℤ)) := by
  simpa using genus_insertion m hm g 1

/-- Inserting a marked-block projector selects just that summand. -/
theorem genus_marked (hm : ∀ i, m i ≠ 0) (g : ℕ) (i : I) :
    epsZ m (projection i * handle m ^ g) = m i ^ (2 - 2 * (g : ℤ)) := by
  rw [epsZ, weightedSum_projection_mul, handle_weight m hm]

end NCV.CardyXII
