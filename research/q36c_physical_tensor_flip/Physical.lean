import Std
namespace PhysicalTensor
def bx (a b : Bool) := Bool.xor a b
theorem flip (a b c d e : Bool) :
    bx (a && b && c) (a && d && e) =
    bx (a && bx b d && c) (a && d && bx c e) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide
theorem split (a b c d : Bool) :
    (a && b && c) = bx (bx a d && b && c) (d && b && c) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem merge (a b c d : Bool) :
    bx (a && b && c) (a && b && d) = (a && b && bx c d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem row_add (a b x y : Bool) :
    ((a == x) && (b == y)) = ((a == x) && (bx a b == bx x y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide
theorem square_free (a b : Bool) : (a && bx a b) = bx a (a && b) := by
  cases a <;> cases b <;> decide
theorem commute (a b x y : Bool) :
    bx (bx x (a && b)) y = bx (bx x y) (a && b) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide
#print axioms flip
#print axioms split
#print axioms merge
#print axioms row_add
#print axioms square_free
#print axioms commute
end PhysicalTensor
