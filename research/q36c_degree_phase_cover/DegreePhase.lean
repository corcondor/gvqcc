import Std
namespace DegreePhase
def bx (a b : Bool) := Bool.xor a b
theorem dirty_phase (m a b t r : Bool) :
    bx (m && ((bx t (m && (a && b))) && r)) (m && (t && r)) =
      (m && ((a && b) && r)) := by
  cases m <;> cases a <;> cases b <;> cases t <;> cases r <;> decide
theorem dirty_restore (m a b t : Bool) :
    bx (bx t (m && (a && b))) (m && (a && b)) = t := by
  cases m <;> cases a <;> cases b <;> cases t <;> decide
theorem affine_xor_phase (m a b : Bool) :
    bx (m && a) (m && b) = (m && bx a b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem equation_row_add (a b x y : Bool) :
    ((a == x) && (b == y)) = ((a == x) && (bx a b == bx x y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide
theorem signed_literal (a neg : Bool) :
    bx a neg = (a == !neg) := by
  cases a <;> cases neg <;> decide
#print axioms dirty_phase
#print axioms dirty_restore
#print axioms affine_xor_phase
#print axioms equation_row_add
#print axioms signed_literal
end DegreePhase
