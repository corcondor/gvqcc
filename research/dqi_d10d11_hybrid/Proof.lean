import Std
namespace D10D11Hybrid

def x (a b : Bool) : Bool := Bool.xor a b

theorem shear_inverse (a b : Bool) : x (x a b) b = a := by
  cases a <;> cases b <;> decide

theorem product_hmr_debt (a b m : Bool) : x ((a && b) && m) (a && b && m) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem phase_mux (g p q : Bool) : x (g && p) (!g && q) = (if g then p else q) := by
  cases g <;> cases p <;> cases q <;> decide

theorem cubic_shared_pair (a b c d : Bool) :
    x (a && b && c) (a && b && d) = (a && b && x c d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem cubic_duplicate (a b : Bool) : (a && a && b) = (a && b) := by
  cases a <;> cases b <;> decide

theorem triangular_pivot_unique (a b c : Bool) :
    (x a b = c) ↔ (b = x a c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem ghost_systematic_nonzero (a : Bool) (h : a = true) : x a false = true := by
  simp [x,h]

theorem guard_cost_admission (old new : Nat) (h : old+2 ≤ new) : old+1 < new := by omega
theorem exact_incumbent (old new : Nat) : old ≤ (if old < new then new else old) := by
  split
  · omega
  · omega
end D10D11Hybrid
#print axioms D10D11Hybrid.shear_inverse
#print axioms D10D11Hybrid.product_hmr_debt
#print axioms D10D11Hybrid.phase_mux
#print axioms D10D11Hybrid.cubic_shared_pair
#print axioms D10D11Hybrid.cubic_duplicate
#print axioms D10D11Hybrid.triangular_pivot_unique
#print axioms D10D11Hybrid.ghost_systematic_nonzero
#print axioms D10D11Hybrid.guard_cost_admission
#print axioms D10D11Hybrid.exact_incumbent
