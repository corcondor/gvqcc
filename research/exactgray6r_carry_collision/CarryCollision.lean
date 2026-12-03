import Std
set_option autoImplicit false
namespace CarryCollision
def x (a b : Bool) : Bool := Bool.xor a b
def clear (a g : Bool) : Bool := if g then false else a
def bit (b : Bool) : Nat := if b then 1 else 0
def full (a b z : Bool) : Bool × Bool :=
  let u := x a b
  let v := x b z
  let carry := x (clear v u) z
  (x u z, carry)
theorem full_weight (a b z : Bool) :
  bit (full a b z).1 + 2 * bit (full a b z).2 = bit a + bit b + bit z := by
  cases a <;> cases b <;> cases z <;> decide
def half (a b : Bool) : Bool × Bool :=
  let u := x a b
  (u, clear b u)
theorem half_weight (a b : Bool) :
  bit (half a b).1 + 2 * bit (half a b).2 = bit a + bit b := by
  cases a <;> cases b <;> decide
def ripple (a b c : Bool) : Bool × Bool :=
  let u := x a b
  let carry := x (clear (x b c) u) c
  (x u c, carry)
theorem ripple_weight (a b c : Bool) :
  bit (ripple a b c).1 + 2 * bit (ripple a b c).2 = bit a + bit b + bit c := by
  cases a <;> cases b <;> cases c <;> decide
theorem restore_guard (a b g : Bool) :
    x (clear (x a b) g) b = (if g then b else a) := by
  cases a <;> cases b <;> cases g <;> decide
theorem screen_bound : (1024 * 1023 / 2 : Nat) < 2^19 := by decide
theorem counter_bound : (12096 : Nat) = 12080 + 16 := by decide
theorem compact_ops : (496738842 - 489760686 : Nat) = 6978156 := by decide
theorem adaptive_budget : (498681417 : Nat) < 499000000 := by decide
#print axioms full_weight
#print axioms half_weight
#print axioms ripple_weight
#print axioms restore_guard
#print axioms screen_bound
#print axioms compact_ops
#print axioms adaptive_budget
end CarryCollision
