import Std
set_option autoImplicit false
namespace FactorForest
def x (a b : Bool) : Bool := Bool.xor a b
theorem union_phase (a b : Bool) :
    (a || b) = x (x a b) (a && b) := by
  cases a <;> cases b <;> decide
theorem triple_release (a b c m : Bool) :
    x (m && (a && b && c)) (m && a && b && c) = false := by
  cases a <;> cases b <;> cases c <;> cases m <;> decide
theorem temporary_pair (a b c : Bool) :
    (x (a && b) (a && b), (a && b && c)) = (false, (a && b && c)) := by
  cases a <;> cases b <;> cases c <;> decide
theorem observer_distribute (m a b : Bool) :
    (m && x a b) = x (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem accounting :
    (2 * (8 * 3 + 7) : Nat) = 62 ∧
    (2 * (8 + 7) : Nat) = 30 ∧
    (2 * 62 + 16 : Nat) = 140 ∧
    (2 * 99 + 59 : Nat) = 257 := by decide
#print axioms union_phase
#print axioms triple_release
#print axioms temporary_pair
#print axioms observer_distribute
#print axioms accounting
end FactorForest
