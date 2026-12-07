import Init
namespace TemporalProductLedger
def bx (a b : Bool) := Bool.xor a b
theorem hmr_debt (phase x p r : Bool) :
  bx (bx phase (bx x p && r)) (p && r) = bx phase (x && r) := by
  cases phase <;> cases x <;> cases p <;> cases r <;> decide
theorem encoded_fanout (x y p : Bool) :
  bx (bx y x) (bx x p) = bx y p := by
  cases x <;> cases y <;> cases p <;> decide
theorem paid_count : (318484 : Nat) - 3 = 318481 := by decide
theorem instruction_count : (479712768 : Nat) - 1926 + 6 = 479710848 := by decide
#print axioms hmr_debt
#print axioms encoded_fanout
#print axioms paid_count
#print axioms instruction_count
end TemporalProductLedger
