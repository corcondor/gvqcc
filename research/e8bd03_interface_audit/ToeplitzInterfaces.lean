import Mathlib

namespace ToeplitzInterfaces
open scoped BigOperators

/-- Applies to the actual binary matrix too (choose K = ZMod 2), so the
    observer mask is a dual bit-coordinate vector, not an assumed primal word. -/
theorem observer_transpose {K : Type*} [CommSemiring K] {n : Nat}
    (a : Fin n → Fin n → K) (x m : Fin n → K) :
    (∑ i, m i * (∑ j, a i j * x j)) =
      ∑ j, (∑ i, m i * a i j) * x j := by
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  exact (mul_assoc (m i) (a i j) (x j)).symm

theorem observed_transpose {K P : Type*} [CommSemiring K] {n : Nat}
    (observe : K → P) (a : Fin n → Fin n → K) (x m : Fin n → K) :
    observe (∑ i, m i * (∑ j, a i j * x j)) =
      observe (∑ j, (∑ i, m i * a i j) * x j) := by
  rw [observer_transpose]

/-- Rectangular form used by the real 55 by 72 hash. -/
theorem observer_transpose_rect {K : Type*} [CommSemiring K] {r c : Nat}
    (a : Fin r → Fin c → K) (x : Fin c → K) (m : Fin r → K) :
    (∑ i, m i * (∑ j, a i j * x j)) =
      ∑ j, (∑ i, m i * a i j) * x j := by
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  exact (mul_assoc (m i) (a i j) (x j)).symm

/-- Pulling a measured hash mask through a bilinear tensor contracts its output
    coordinate first. The input linear forms and tensor rank stay unchanged. -/
theorem tensor_observer_transport {K : Type*} [CommSemiring K] {r c t : Nat}
    (a : Fin r → Fin c → K) (m : Fin r → K)
    (l u : Fin t → K) (z : Fin t → Fin c → K) :
    (∑ i, m i * (∑ j, a i j * (∑ k, (l k * u k) * z k j))) =
      ∑ k, (l k * u k) * (∑ j, (∑ i, m i * a i j) * z k j) := by
  rw [observer_transpose_rect]
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro k _
  apply Finset.sum_congr rfl
  intro j _
  ring

/-- Retaining the coefficient and RHS registers permits an XOR update without
    requiring an inverse of the coefficient-dependent Toeplitz matrix. -/
theorem retained_xor_update (x y : Bool) : ((y ^^ x) ^^ x) = y := by
  cases x <;> cases y <;> rfl

def lower2 {K : Type*} [Semiring K] (a x : K × K) : K × K :=
  (a.1 * x.1, a.2 * x.1 + a.1 * x.2)

/-- Even a Toeplitz matrix can discard a nonzero coordinate. An inverse cannot
    be introduced merely because the forward map has Toeplitz structure. -/
theorem singular_toeplitz_collision {K : Type*} [Semiring K] (a : K) :
    lower2 (0, a) (0, (0 : K)) = lower2 (0, a) (0, (1 : K)) := by
  simp [lower2]

theorem singular_toeplitz_not_injective {K : Type*} [Semiring K] [Nontrivial K]
    (a : K) : ¬ Function.Injective (lower2 (0, a)) := by
  intro h
  have eq := h (singular_toeplitz_collision a)
  have bad : (0 : K) = 1 := congrArg Prod.snd eq
  exact zero_ne_one bad

#print axioms observer_transpose
#print axioms observed_transpose
#print axioms observer_transpose_rect
#print axioms tensor_observer_transport
#print axioms retained_xor_update
#print axioms singular_toeplitz_collision
#print axioms singular_toeplitz_not_injective

end ToeplitzInterfaces
