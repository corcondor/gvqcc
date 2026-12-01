import Std
namespace QV2Joint
def bx (a b : Bool) : Bool := Bool.xor a b
theorem phase_repay (v m p : Bool) : bx (bx p (m && v)) (m && v) = p := by
  cases v <;> cases m <;> cases p <;> decide
theorem affine_erase_two (x y c : Bool) :
    bx (bx (bx (bx (bx x y) c) c) x) y = false := by
  cases x <;> cases y <;> cases c <;> decide
theorem product_retain (a b : Bool) :
    bx (bx false (a && b)) (a && b) = false := by
  cases a <;> cases b <;> decide
theorem compose_state_phase (v m p x y c : Bool)
    (h : v = bx (bx x y) c) :
    (bx (bx (bx v c) x) y, bx (bx p (m && v)) (m && v)) = (false, p) := by
  subst v
  cases m <;> cases p <;> cases x <;> cases y <;> cases c <;> decide
#print axioms phase_repay
#print axioms affine_erase_two
#print axioms product_retain
#print axioms compose_state_phase
end QV2Joint
