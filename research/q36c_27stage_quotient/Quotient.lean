import Std
set_option autoImplicit false
namespace QuotientAudit
def x (a b : Bool) := Bool.xor a b
def m (a b : Bool) := Bool.and a b
theorem polar (a b c d : Bool) :
    x (x (m (x a b) (x c d)) (m a c)) (m b d) =
    x (m a d) (m b c) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem cancel_common (a b c : Bool) :
    x (x a b) (x a c) = x b c := by
  cases a <;> cases b <;> cases c <;> decide
theorem bilinear_accumulate (r a b u : Bool) :
    x (x r (m a b)) (m a u) = x r (m a (x b u)) := by
  cases r <;> cases a <;> cases b <;> cases u <;> decide
theorem count_27 : (List.range 27).foldl (fun s j => s + (8+j)*42) 0 = 23814 := by decide
#print axioms polar
#print axioms cancel_common
#print axioms bilinear_accumulate
#print axioms count_27
end QuotientAudit
