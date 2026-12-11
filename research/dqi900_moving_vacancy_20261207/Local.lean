import Init
namespace MovingVacancy
def bx (x y : Bool) : Bool := Bool.xor x y
theorem phase_distributive (r h l : Bool) :
    (r && bx h l) = bx (r && h) (r && l) := by
  cases r <;> cases h <;> cases l <;> decide
theorem pivot_change (x a h d : Bool) :
    bx (bx x (d && h)) (d && bx a h) = bx x (d && a) := by
  cases x <;> cases a <;> cases h <;> cases d <;> decide
theorem control_invariant (x h : Bool) :
    bx x (false && h) = x := by
  cases x <;> cases h <;> decide
theorem product_displacement (a b h da db : Bool) :
    (bx a (da && h) && bx b (db && h)) =
    bx (a && b) (h && bx (bx (da && b) (db && a)) (da && db)) := by
  cases a <;> cases b <;> cases h <;> cases da <;> cases db <;> decide
theorem phase_repayment (phase r h l : Bool) :
    bx (bx phase (r && h)) (r && l) =
    bx phase (r && bx h l) := by
  cases phase <;> cases r <;> cases h <;> cases l <;> decide
#print axioms phase_distributive
#print axioms pivot_change
#print axioms control_invariant
#print axioms product_displacement
#print axioms phase_repayment
end MovingVacancy
