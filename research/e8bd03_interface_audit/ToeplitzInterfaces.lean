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

/-- The PR377 cubic recurrence is a quadratic residual followed by one finite
    difference. Prefix restoration is handled separately by XOR involution. -/
theorem cubic_difference_factorization {K : Type*} [CommSemiring K]
    (a b x0 x1 x2 x3 : K) :
    (x3 + a*x2 + b*x1) + (x2 + a*x1 + b*x0) =
      x3 + (a+1)*x2 + (b+a)*x1 + b*x0 := by ring

/-- Scalar coordinate algebra for the quadratic extension. The physical bit
    masks also require observer_transpose_rect for multiplication by delta. -/
theorem extension_observer_pullback {K : Type*} [CommSemiring K]
    (w0 w1 p q t delta : K) :
    w0*(p+delta*q) + w1*(t+p) =
      (w0+w1)*p + (delta*w0)*q + w1*t := by ring

theorem observer_add {K : Type*} [CommSemiring K] {n : Nat}
    (m x y : Fin n → K) :
    (∑ i, m i * (x i + y i)) = (∑ i, m i*x i) + (∑ i, m i*y i) := by
  simp only [mul_add, Finset.sum_add_distrib]

/-- A dirty output can borrow another dirty output as a fanout pivot. The
    original value cancels after the pivot increment, leaving only f v. -/
theorem dirty_output_transport {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (f : A →+ B) (h : ∀ x : B, x+x=0) (y : B) (p v : A) :
    (y + f p) + f (p+v) = y + f v := by
  rw [map_add]
  calc
    y+f p+(f p+f v) = y+(f p+f p)+f v := by abel
    _ = y+f v := by rw [h]; simp

/-- Consecutive frames sharing the same pivot need only their sum as update. -/
theorem shared_dirty_frame {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (f g : A →+ B) (h : ∀ x : B, x+x=0) (y : B) (p : A) :
    (y+f p) + (f p+g p) = y+g p := by
  calc
    y+f p+(f p+g p) = y+(f p+f p)+g p := by abel
    _ = y+g p := by rw [h]; simp

/-- After applying the linear quotient, terms with a zero output vector can
    be removed. The certificate concerns the projected map, not full rank. -/
theorem discard_kernel_terms {K V : Type*} [Semiring K] [AddCommMonoid V]
    [Module K V] [DecidableEq V] {n : Nat} (l r : Fin n → K) (z : Fin n → V) :
    (∑ i, (l i*r i) • z i) =
      (Finset.univ.filter (fun i => z i ≠ 0)).sum (fun i => (l i*r i) • z i) := by
  rw [Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro i _
  by_cases h : z i = 0 <;> simp [h]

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
#print axioms cubic_difference_factorization
#print axioms extension_observer_pullback
#print axioms observer_add
#print axioms dirty_output_transport
#print axioms shared_dirty_frame
#print axioms discard_kernel_terms
#print axioms retained_xor_update
#print axioms singular_toeplitz_collision
#print axioms singular_toeplitz_not_injective

end ToeplitzInterfaces
