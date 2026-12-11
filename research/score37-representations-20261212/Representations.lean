import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace Score37

section Evaluation

variable {K : Type*} [Field K]

theorem momentValue (a slope z r : K) (h : a * slope * z = 1) :
    (a * slope * r) * z = r := by
  calc
    (a * slope * r) * z = (a * slope * z) * r := by ring
    _ = r := by rw [h, one_mul]

theorem welchConstraint (p t m n b : K) (h : p * t = m * n + b) (hm : m = 0) :
    b = t * p := by
  simp [hm] at h
  rw [← h, mul_comm]

theorem welchNumerator (p t m n b : K) (h : p * t = m * n + b) (hm : m ≠ 0) :
    (p * t - b) / m = n := by
  apply (div_eq_iff hm).2
  rw [h]
  ring

end Evaluation

theorem radixResidual (scale x y digit radix residual : ℤ)
    (h : residual = scale - x * y ^ 2) :
    radix ^ 2 * residual - x * digit * (2 * radix * y + digit) =
      radix ^ 2 * scale - x * (radix * y + digit) ^ 2 := by
  rw [h]
  ring

theorem rotateProduct {K : Type*} [CommRing K] (c s a b x y : K)
    (h : c ^ 2 + s ^ 2 = 1) :
    (a * c + b * s) * (x * c + y * s) +
      (b * c - a * s) * (y * c - x * s) = a * x + b * y := by
  calc
    _ = (c ^ 2 + s ^ 2) * (a * x + b * y) := by ring
    _ = _ := by rw [h, one_mul]

#print axioms momentValue
#print axioms welchConstraint
#print axioms welchNumerator
#print axioms radixResidual
#print axioms rotateProduct

end Score37
