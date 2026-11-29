import Mathlib

namespace GVQCC.PreLoss24

variable {K : Type*} [Field K]

/-- Totalize the multiplier only on its singular chart. This algebraic
    model does not assert that a surrounding physical decoder is injective. -/
noncomputable def safe (b : K) : K := by
  classical
  exact if b = 0 then 1 else b

theorem safe_ne_zero (b : K) : safe b ≠ 0 := by
  unfold safe
  by_cases h : b = 0 <;> simp [h]

theorem store_recover (a b : K) : (a * safe b) / safe b = a := by
  field_simp [safe_ne_zero b]

theorem zero_chart (a : K) : a * safe 0 = a := by
  simp [safe]

theorem ordinary_chart (a b : K) (h : b ≠ 0) :
    a * safe b = a * b := by
  simp [safe, h]

theorem shift_derivative (a b d : K) :
    a * (b + d) - a * b = a * d := by ring

theorem pooled_phase (f u v w m n : Bool) :
    ((m && (f && u && v)) ^^ (n && (f && u && w))) =
      (f && u && ((m && v) ^^ (n && w))) := by
  cases f <;> cases u <;> cases v <;> cases w <;> cases m <;> cases n <;> rfl

theorem group_root (a b c d e : Bool) :
    (((a && b) && c) && (d && e)) = (a && b && c && d && e) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> rfl

theorem hmr_root_repay (m a b c : Bool) :
    ((m && (a && b && c)) ^^ (if m then (a && b && c) else false)) = false := by
  cases m <;> cases a <;> cases b <;> cases c <;> rfl

theorem count_grouped :
    (4 * 2 + 6 + 9 + 24 + 8 + 4 : ℕ) = 59 := by decide

theorem count_saving :
    (99 + 69 : ℕ) - (99 + 59) = 10 := by decide

#print axioms safe_ne_zero
#print axioms store_recover
#print axioms zero_chart
#print axioms ordinary_chart
#print axioms shift_derivative
#print axioms pooled_phase
#print axioms group_root
#print axioms hmr_root_repay
#print axioms count_grouped
#print axioms count_saving
end GVQCC.PreLoss24
