import Std
namespace AffineMeasurement
def bx (a b : Bool) := Bool.xor a b
theorem invertible_coordinate (p u : Bool) :
    bx (bx p u) u = p := by cases p <;> cases u <;> decide
theorem direction_erase (x d v : Bool) :
    bx (bx x (d && v)) (d && v) = x := by
  cases x <;> cases d <;> cases v <;> decide
theorem linear_transport (a b da db : Bool) :
    bx (bx a da) (bx b db) = bx (bx a b) (bx da db) := by
  cases a <;> cases b <;> cases da <;> cases db <;> decide
theorem nonlinear_barrier (a b t delta : Bool) :
    bx (bx t delta) (a && b) = bx (bx t (a && b)) delta := by
  cases a <;> cases b <;> cases t <;> cases delta <;> decide
theorem old_new_measurement_phase (x y m : Bool) (h : x = y) :
    (m && x) = (m && y) := by rw [h]
theorem guard_phase (g a b : Bool) :
    (g && bx a b) = bx (g && a) (g && b) := by
  cases g <;> cases a <;> cases b <;> decide
#print axioms invertible_coordinate
#print axioms direction_erase
#print axioms linear_transport
#print axioms nonlinear_barrier
#print axioms old_new_measurement_phase
#print axioms guard_phase
end AffineMeasurement
