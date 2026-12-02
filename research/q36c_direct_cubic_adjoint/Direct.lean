import Std
set_option autoImplicit false
namespace DirectCubicAdjoint
def x (a b : Bool) : Bool := Bool.xor a b
theorem xor_assoc (a b c : Bool) :
  x (x a b) c = x a (x b c) := by cases a <;> cases b <;> cases c <;> decide
theorem mask_split (m u v : Bool) :
  (Bool.and m (x u v)) = x (Bool.and m u) (Bool.and m v) := by
  cases m <;> cases u <;> cases v <;> decide
theorem transpose_pair (m n a b c d : Bool) :
  x (m && x (a && c) (b && d)) (n && x (a && d) (b && c)) =
  x (a && x (m && c) (n && d)) (b && x (m && d) (n && c)) := by
  cases m <;> cases n <;> cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem cubic_repay (a b d m : Bool) :
  x (m && (a && b && d)) (a && b && (m && d)) = false := by
  cases a <;> cases b <;> cases d <;> cases m <;> decide
theorem linear_repay (a b m : Bool) :
  x (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem split_repay (a b d m u : Bool) :
  x (m && (x u (a && b) && d))
    (x (m && u && d) (a && b && (m && d))) = false := by
  cases a <;> cases b <;> cases d <;> cases m <;> cases u <;> decide
theorem zero_mask (a b : Bool) : (a && b && false) = false := by
  cases a <;> cases b <;> decide
theorem dirty_conjugation (q p : Bool) : x (x q p) p = q := by
  cases q <;> cases p <;> decide
-- Conditional half-paid difference and exact fair-mask exceptional terms.
theorem exact_cost_accounting :
  (831 + 831 + 827 : Nat) - (826 + 831 + 827) = 5 ∧
  (89 + 89 + 87 : Nat) = 265 := by decide
#print axioms xor_assoc
#print axioms mask_split
#print axioms transpose_pair
#print axioms cubic_repay
#print axioms linear_repay
#print axioms split_repay
#print axioms zero_mask
#print axioms dirty_conjugation
#print axioms exact_cost_accounting
end DirectCubicAdjoint
