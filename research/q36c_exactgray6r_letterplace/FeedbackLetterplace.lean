import Std
set_option autoImplicit false
namespace FeedbackLetterplace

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

def flags (a b : Bool) : Bool × Bool × Bool :=
  (!a && !b, a, b && !a)
theorem one_hot (a b : Bool) :
  bit (flags a b).1 + bit (flags a b).2.1 + bit (flags a b).2.2 = 1 := by
  cases a <;> cases b <;> decide

theorem phase_derivative (p m u v : Bool) :
  x (x p (m && u)) (m && v) = x p (m && x u v) := by
  cases p <;> cases m <;> cases u <;> cases v <;> decide

theorem zero_coin (p m u v : Bool) (h : x u v = false) :
  x (x p (m && u)) (m && v) = p := by
  rw [phase_derivative, h]
  cases p <;> cases m <;> decide

theorem compact_ops : (496738842 - 489760686 : Nat) = 6978156 := by decide
theorem feedback_budget : (490832686 : Nat) < 499000000 := by decide
theorem paired_gain : (161847104 - 161846928 : Nat) = 176 := by decide
#print axioms full_weight
#print axioms half_weight
#print axioms one_hot
#print axioms phase_derivative
#print axioms zero_coin
#print axioms compact_ops
#print axioms feedback_budget
#print axioms paired_gain
end FeedbackLetterplace
