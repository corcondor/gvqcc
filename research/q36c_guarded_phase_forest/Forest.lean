import Std
set_option autoImplicit false
namespace GuardedPhaseForest
def x (a b : Bool) : Bool := Bool.xor a b
def parity : List Bool → Bool
 | [] => false
 | h::t => x h (parity t)
theorem common_plane (a b u v g h : Bool) :
    x (a && b && g && u) (a && b && h && v) =
      (a && b && x (g && u) (h && v)) := by
  cases a <;> cases b <;> cases u <;> cases v <;> cases g <;> cases h <;> decide
theorem pool (a b : Bool) (xs : List Bool) :
    parity (xs.map fun z => a && b && z) = (a && b && parity xs) := by
  induction xs with
  | nil => cases a <;> cases b <;> rfl
  | cons h t ih =>
    simp only [List.map_cons, parity, ih]
    generalize h0 : parity t = r
    cases a <;> cases b <;> cases h <;> cases r <;> decide
theorem restore_pivot (v p : Bool) : x (x v p) p = v := by cases v <;> cases p <;> decide
theorem first_active (seen g : Bool) :
    (!seen && g) || seen = (seen || g) := by cases seen <;> cases g <;> decide
theorem exclusive (seen g h : Bool) :
    (!seen && g && !(seen || g) && h) = false := by
  cases seen <;> cases g <;> cases h <;> decide
theorem lower_chart (a b z : Bool) :
    ((x a b) && b && z) = x (a && b && z) (b && z) := by
  cases a <;> cases b <;> cases z <;> decide
#print axioms common_plane
#print axioms pool
#print axioms restore_pivot
#print axioms first_active
#print axioms exclusive
#print axioms lower_chart
end GuardedPhaseForest
