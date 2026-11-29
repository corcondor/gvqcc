import Mathlib

namespace DQITask5

theorem fused_chart {K : Type*} [Field K] (a b f u t : K) :
    t + a * b + f * (a * u) = t + a * (b + f * u) := by ring

theorem shift_reversal {K : Type*} [Field K] (b f u : K) :
    b + f * u - f * u = b := by ring

theorem invariant_admission (w : ℕ) (root : Bool) (h : w ≤ 35) :
    (w - (if root then 1 else 0) ≤ 34) ↔ (w < 35 ∨ root = true) := by
  cases root <;> simp_all
  omega

theorem repair_paid : 3 * 7 + 2 + 2 * 6 = 35 := by decide

end DQITask5

#print axioms DQITask5.fused_chart
#print axioms DQITask5.shift_reversal
#print axioms DQITask5.invariant_admission
#print axioms DQITask5.repair_paid
