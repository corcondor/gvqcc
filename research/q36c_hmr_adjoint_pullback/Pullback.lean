import Std
set_option autoImplicit false
namespace Q36cAdjointPullback
def x (a b : Bool) : Bool := Bool.xor a b
def xorList : List Bool → Bool
 | [] => false
 | h :: t => x h (xorList t)
def updateList (v : Bool) (l : List Bool) : Bool := x v (xorList l)
-- Existing HMR moved to the start of a target-only XOR interval.
-- The same outcome m is used to repay each update.
theorem phase_linear (m a b : Bool) :
    (m && x a b) = x (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem phase_list (m : Bool) (l : List Bool) :
    (m && xorList l) = xorList (l.map fun t => m && t) := by
  induction l with
  | nil => cases m <;> decide
  | cons h t ih =>
    simp only [xorList, List.map_cons]
    rw [phase_linear, ih]
theorem pullback (v m : Bool) (l : List Bool) :
    (false, m && updateList v l) =
      (false, x (m && v) (xorList (l.map fun t => m && t))) := by
  simp only [updateList]
  rw [phase_linear, phase_list]
theorem guarded_ccx (m g a b : Bool) :
    (m && (g && a && b)) = (m && g && a && b) := by
  cases m <;> cases g <;> cases a <;> cases b <;> decide
theorem copy_coin (old m : Bool) :
    x false m = m := by cases old <;> cases m <;> decide
#print axioms phase_linear
#print axioms phase_list
#print axioms pullback
#print axioms guarded_ccx
#print axioms copy_coin
end Q36cAdjointPullback
