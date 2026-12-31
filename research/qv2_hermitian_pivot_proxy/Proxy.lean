import Std
namespace PivotProxy
def bx (a b : Bool) : Bool := Bool.xor a b
def parity5 (a b c d e : Bool) := bx (bx (bx (bx a b) c) d) e
theorem parity_as_control (a b c d e : Bool) :
    (a && b && c && d && e) = (parity5 a b c d e && b && c && d && e) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide
theorem guard_proxy (g a b c d e q : Bool) :
    (g && a && b && c && d && e && q) =
    (g && parity5 a b c d e && b && c && d && e && q) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases q <;> decide
theorem fanout (a b c d e old : Bool) :
    bx (bx (bx (bx (bx old a) b) c) d) e = bx old (parity5 a b c d e) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases old <;> decide
theorem measurement_adjoint (a b c d e m p : Bool) :
    bx (bx (bx (bx (bx (bx p (m && parity5 a b c d e)) (m && a)) (m && b)) (m && c)) (m && d)) (m && e) = p := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases m <;> cases p <;> decide
theorem guard_cost (g : Bool) :
    (4 : Nat) - (if g then 4 else 0) = (if g then 0 else 4) := by cases g <;> decide
theorem coupled_cost (inactive : Nat) :
    4 * inactive = 4 * inactive := rfl
#print axioms parity_as_control
#print axioms guard_proxy
#print axioms fanout
#print axioms measurement_adjoint
#print axioms guard_cost
#print axioms coupled_cost
end PivotProxy
