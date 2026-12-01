import Lean
set_option warningAsError true
theorem hmr_phase_debt (a b m : Bool) :
    Bool.xor (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem prefix_product_assoc (a b c : Bool) :
    ((a && b) && c) = (a && (b && c)) := by
  cases a <;> cases b <;> cases c <;> decide
theorem guard_xor (g x y : Bool) :
    (g && Bool.xor x y) = Bool.xor (g && x) (g && y) := by
  cases g <;> cases x <;> cases y <;> decide
theorem expected_paid_quarter_units : 114 - 112 = (2 : Nat) := by decide
#print axioms hmr_phase_debt
#print axioms prefix_product_assoc
#print axioms guard_xor
#print axioms expected_paid_quarter_units
