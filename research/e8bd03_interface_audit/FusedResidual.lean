import Std

namespace FusedResidual

/-- Routed linear forms retain the accumulator and change only the mask delta. -/
theorem routed_form (t a b : Bool) :
    (t ^^ a) ^^ (a ^^ b) = t ^^ b := by
  cases t <;> cases a <;> cases b <;> decide

/-- A measured cached root r=p*x*y can repay its phase by rebuilding p only
    when m=true, followed by CCZ(p,x,y). -/
theorem conditional_root_phase (m p x y : Bool) :
    (m && ((p && x) && y)) =
      (if m then ((p && x) && y) else false) := by
  cases m <;> cases p <;> cases x <;> cases y <;> decide

theorem measured_root_repaid (m p x y : Bool) :
    (m && ((p && x) && y)) ^^
      (if m then ((p && x) && y) else false) = false := by
  cases m <;> cases p <;> cases x <;> cases y <;> decide

/-- An uncomputed zero temporary has no HMR phase. Its random draw must still
    be consumed if later observations depend on the same RNG stream. -/
theorem omitted_zero_hmr (coin : Bool) : (false && coin) = false := by
  cases coin <;> decide

/-- Conditional cleanup is safe in both branches, including the zero branch. -/
theorem conditional_cleanup (m a b coin : Bool) :
    ((if m then (a && b) else false) && coin) ^^
      (m && a && b && coin) = false := by
  cases m <;> cases a <;> cases b <;> cases coin <;> decide

theorem two_product_phase (m a b c d : Bool) :
    (m && ((a && b) ^^ (c && d))) =
      ((m && a && b) ^^ (m && c && d)) := by
  cases m <;> cases a <;> cases b <;> cases c <;> cases d <;> decide

/-- Here z counts shots where the private measured root coin is one. -/
theorem executed_paid_bound (n z : Nat) (h : z ≤ n) :
    617 * n + 23 * z ≤ 640 * n := by omega

theorem executed_ccx_bound (n z : Nat) (h : z ≤ n) :
    616 * n + 22 * z ≤ 639 * n := by omega

theorem static_counts :
    2 * (2*99 + 2*42) + 74 = (638 : Nat) ∧ 638+2 = (640 : Nat) := by decide

theorem uniform_coin_expectations :
    2*617+23 = (1257 : Nat) ∧ 2*616+22 = (1254 : Nat) := by decide

theorem width : 4*17*12 + 55 + 29 = (900 : Nat) := by decide

theorem projected_paid : 2*(96+96+39+36)+55+13+14 = (616 : Nat) := by decide
theorem projected_ccx : 2*(96+96+39+36)+54+12+13 = (613 : Nat) := by decide
theorem projected_expectation : 2*589+13+14 = (1205 : Nat) := by decide
theorem projected_max_below_parent_min : (616 : Nat) < 617 := by decide

#print axioms routed_form
#print axioms conditional_root_phase
#print axioms measured_root_repaid
#print axioms omitted_zero_hmr
#print axioms conditional_cleanup
#print axioms two_product_phase
#print axioms executed_paid_bound
#print axioms executed_ccx_bound
#print axioms static_counts
#print axioms uniform_coin_expectations
#print axioms width
#print axioms projected_paid
#print axioms projected_ccx
#print axioms projected_expectation
#print axioms projected_max_below_parent_min

end FusedResidual
