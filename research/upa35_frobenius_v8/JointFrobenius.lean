import Mathlib

namespace UPA35

-- Local algebraic contract, not a proof of the emitted KMB.
-- The two rows may use overlapping input coefficients.
theorem joint_eval_transport {K : Type*} [CommRing K]
    (a x u r v : K) :
    r * (a * x + u) + (v - r * u) = (r * a) * x + v := by ring

theorem joint_eval_char2 {K : Type*} [CommRing K]
    (a x u r v : K) (h : (2 : K) = 0) :
    r * (a * x + u) + (v + r * u) = (r * a) * x + v := by
  calc
    _ = (r * a) * x + v + (2 : K) * (r * u) := by ring
    _ = _ := by rw [h, zero_mul, add_zero]

-- Cancels the measurement-dependent linear contribution on a dirty line.
theorem phase_echo {K : Type*} [CommRing K]
    (m d f : K) (h : (2 : K) = 0) :
    m * d + m * (d + f) = m * f := by
  calc
    _ = m * f + (2 : K) * (m * d) := by ring
    _ = _ := by rw [h, zero_mul, add_zero]

#print axioms joint_eval_transport
#print axioms joint_eval_char2
#print axioms phase_echo
end UPA35
