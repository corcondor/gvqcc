import Std
set_option autoImplicit false
namespace Q36cStableCut
def x (a b : Bool) : Bool := Bool.xor a b
def n (a : Bool) : Nat := if a then 1 else 0
theorem stable_phase_parity (g h a b c : Bool) :
    x (g && a && b && c) (h && a && b && c) = (x g h && a && b && c) := by
  cases g <;> cases h <;> cases a <;> cases b <;> cases c <;> decide
theorem shared_control_phase (g a b c d : Bool) :
    x (g && a && b && c) (g && a && b && d) = (g && a && b && x c d) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem shared_control_data (g a b c t : Bool) :
    x (x t (g && a && b)) (g && a && c) = x t (g && a && x b c) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases t <;> decide
theorem stable_data_parity (g h a b t : Bool) :
    x (x t (g && a && b)) (h && a && b) = x t (x g h && a && b) := by
  cases g <;> cases h <;> cases a <;> cases b <;> cases t <;> decide
theorem xor_postpone (t a b : Bool) : x (x t a) b = x (x t b) a := by
  cases t <;> cases a <;> cases b <;> decide
theorem dirty_control_restored (g a b : Bool) : x (x b (g && a)) (g && a) = b := by
  cases g <;> cases a <;> cases b <;> decide
theorem guard_paid (g h : Bool) : n g + n h = n (x g h) + 2 * n (g && h) := by
  cases g <;> cases h <;> decide
#print axioms stable_phase_parity
#print axioms shared_control_phase
#print axioms shared_control_data
#print axioms stable_data_parity
#print axioms xor_postpone
#print axioms dirty_control_restored
#print axioms guard_paid
end Q36cStableCut
