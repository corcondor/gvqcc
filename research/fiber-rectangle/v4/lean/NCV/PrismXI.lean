import Mathlib.LinearAlgebra.Matrix.Trace

/-!
# A ternary cubic separating the prism traces from the extra contraction

Use Witt coordinates `e,z,f = 0,1,2`. We work directly with the transfer and
triangle formulas of `v11/ternary.tex`, not an encoding of the graphs. All
nonzero entries of the example and the inverse Gram matrix are ones, so we
can compute over `ℕ` in the kernel and transport the identities to any semiring.
-/

namespace NCV.PrismXI

abbrev I := Fin 3
abbrev Tensor (K : Type*) := I → I → I → K

/-- The inverse Gram matrix pairs `i` with `2 - i`. -/
def bar (i : I) : I := i.rev

/-- The covariant tensor supported on the permutations of `eez` and on `fff`. -/
def entries (i j k : I) : ℕ :=
  if (i = 0 ∧ j = 0 ∧ k = 1) ∨ (i = 0 ∧ j = 1 ∧ k = 0) ∨
     (i = 1 ∧ j = 0 ∧ k = 0) ∨ (i = 2 ∧ j = 2 ∧ k = 2) then 1 else 0

def castTensor (K : Type*) [Semiring K] (A : Tensor ℕ) : Tensor K := fun i j k => A i j k

def T (K : Type*) [Semiring K] : Tensor K := castTensor K entries

variable {K : Type*} [Semiring K]

/-- Raise the row index of slice `i` with the inverse Gram matrix. -/
def L (A : Tensor K) (i : I) : Matrix I I K := Matrix.of fun j k => A i (bar j) k

/-- One prism rung, with the two matching slots paired by the same form. -/
def R (A : Tensor K) : Matrix (I × I) (I × I) K := Matrix.of fun p q =>
  ∑ i, L A i p.1 q.1 * L A (bar i) p.2 q.2

/-- A triangle with three external slots left open. -/
def triangle (A : Tensor K) : Tensor K := fun i j k =>
  (L A i * L A j * L A k).trace

/-- The outer triangle of three expanded vertices, paired with the unexpanded one. -/
def H (A : Tensor K) : K :=
  ∑ i, ∑ j, ∑ k, A i j k * triangle (triangle A) (bar i) (bar j) (bar k)

private theorem cube_nat : R entries ^ 3 = 0 := by
  apply Matrix.ext
  decide +kernel

private theorem h_nat : H entries = 2 := by decide +kernel

variable (K)

/-- The two adjacent transpositions preserve the tensor. -/
theorem T_symm (i j k : I) :
    T K i j k = T K j i k ∧ T K i j k = T K i k j := by
  have h : ∀ i j k : I, entries i j k = entries j i k ∧ entries i j k = entries i k j := by
    decide +kernel
  exact ⟨congrArg (Nat.cast : ℕ → K) (h i j k).1, congrArg (Nat.cast : ℕ → K) (h i j k).2⟩

theorem cube_zero : R (T K) ^ 3 = 0 := by
  have eq : R (T K) = (Nat.castRingHom K).mapMatrix (R entries) := by
    apply Matrix.ext
    intro i j
    change _ = ((R entries i j : ℕ) : K)
    simp only [R, L, T, castTensor, Matrix.of_apply, Nat.cast_sum, Nat.cast_mul]
  rw [eq, ← map_pow, cube_nat, map_zero]

theorem prism_zero (k : ℕ) (hk : 3 ≤ k) : (R (T K) ^ k).trace = 0 := by
  rw [pow_eq_zero_of_le hk (cube_zero K), Matrix.trace_zero]

private theorem triangle_cast (A : Tensor ℕ) :
    triangle (castTensor K A) = castTensor K (triangle A) := by
  funext i j k
  simp only [triangle, Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, L, castTensor,
    Matrix.of_apply, Nat.cast_sum, Nat.cast_mul]

theorem H_eq_two : H (T K) = 2 := by
  have eq : H (T K) = ((H entries : ℕ) : K) := by
    simp only [H, T, triangle_cast]
    simp only [castTensor, Nat.cast_sum, Nat.cast_mul]
  rw [eq, h_nat, Nat.cast_ofNat]

/-- In characteristic zero the prism traces all vanish but the extra test does not. -/
theorem separation [CharZero K] :
    (∀ k : ℕ, 3 ≤ k → (R (T K) ^ k).trace = 0) ∧ H (T K) ≠ 0 := by
  exact ⟨prism_zero K, by rw [H_eq_two]; exact two_ne_zero⟩

end NCV.PrismXI
