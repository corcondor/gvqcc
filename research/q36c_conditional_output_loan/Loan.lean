import Std
set_option autoImplicit false
namespace ConditionalOutputLoan
def x (a b : Bool) : Bool := Bool.xor a b
def a (u v : Bool) : Bool := Bool.and u v
theorem enabled_zero (u v p : Bool) :
    a (a u v) (x (!u) p) = a (a u v) p := by
  cases u <;> cases v <;> cases p <;> decide
theorem dirty_measure (w p m : Bool) :
    x (a m (x w p)) (a m p) = a m w := by
  cases w <;> cases p <;> cases m <;> decide
theorem dirty_restore (w p : Bool) : x (x w p) p = w := by
  cases w <;> cases p <;> decide
theorem conditional_restore (debt w u v m : Bool) :
    (if debt then a m (x (x w (a u v)) (a u v))
     else x (a m (x w (a u v))) (a m (a u v))) = a m w := by
  cases debt <;> cases w <;> cases u <;> cases v <;> cases m <;> decide
theorem inactive_debt (p : Bool) : a false p = false := by cases p <;> decide
theorem masked_step (g d u v : Bool) :
    a g (x d (a u v)) = x (a g d) (a (a g u) v) := by
  cases g <;> cases d <;> cases u <;> cases v <;> decide
theorem combine_roots (g h u v : Bool) :
    a (a g h) (a u v) = a (a (a g h) u) (a (a g h) v) := by
  cases g <;> cases h <;> cases u <;> cases v <;> decide
theorem phase_projection (m u v : Bool) : a m (x u v) = x (a m u) (a m v) := by
  cases m <;> cases u <;> cases v <;> decide
theorem static_paid : (311618 + 6965 : Nat) = 318583 := by decide
theorem paired_gain : (161855477 - 161853273 : Nat) = 2204 := by decide
#print axioms enabled_zero
#print axioms dirty_measure
#print axioms dirty_restore
#print axioms conditional_restore
#print axioms inactive_debt
#print axioms masked_step
#print axioms combine_roots
#print axioms phase_projection
#print axioms static_paid
#print axioms paired_gain
end ConditionalOutputLoan
