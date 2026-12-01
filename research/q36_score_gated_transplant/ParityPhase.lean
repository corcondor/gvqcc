import Lean
set_option autoImplicit false
namespace ParityPhase

theorem cz_derivative (a b d : Bool) :
    ((a && b) != ((a != d) && b)) = (d && b) := by
  cases a <;> cases b <;> cases d <;> decide

theorem guarded_derivative (g a b d : Bool) :
    ((g && a && b) != (g && (a != d) && b)) = (g && d && b) := by
  cases g <;> cases a <;> cases b <;> cases d <;> decide

theorem parity_uncompute (t a b : Bool) :
    ((((t != a) != b) != b) != a) = t := by
  cases t <;> cases a <;> cases b <;> decide

theorem complement_rotation (p : Bool) (a : Int) :
    (if !p then -a else 0) = (if p then a else 0) - a := by
  cases p <;> simp

theorem two_complement_rotations (p q : Bool) (a b : Int) :
    (if !p then -a else 0) + (if !q then -b else 0) =
      (if p then a else 0) + (if q then b else 0) - (a + b) := by
  cases p <;> cases q <;> simp <;> omega

#print axioms cz_derivative
#print axioms guarded_derivative
#print axioms parity_uncompute
#print axioms complement_rotation
#print axioms two_complement_rotations
end ParityPhase
