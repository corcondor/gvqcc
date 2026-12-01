import Lean
set_option autoImplicit false
namespace SubmittedBase
def xor (a b : Bool) : Bool := a != b
theorem guard_union (g h : Bool) (disjoint : (g && h) = false) :
    (if g then 1 else 0 : Nat) + (if h then 1 else 0 : Nat) =
    (if xor g h then 1 else 0 : Nat) := by
  cases g <;> cases h <;> simp_all [xor]

theorem phase_debt (g h p : Bool) :
    xor (g && p) (h && p) = (xor g h && p) := by
  cases g <;> cases h <;> cases p <;> decide

theorem shared_factor (a b c : Bool) :
    xor (a && b) (a && c) = (a && xor b c) := by
  cases a <;> cases b <;> cases c <;> decide

-- If v3 = v1 xor v2, contract the three scalar contributions.
theorem dependent_tensor (v w p q r : Bool) :
    xor (xor (v && p) (w && q)) (xor v w && r) =
    xor (v && xor p r) (w && xor q r) := by
  cases v <;> cases w <;> cases p <;> cases q <;> cases r <;> decide

theorem context_restore (t a b : Bool) :
    xor (xor t (a && b)) (a && b) = t := by
  cases t <;> cases a <;> cases b <;> decide

theorem context_phase (a b c m : Bool) (h : a = xor b c) :
    (m && a) = xor (m && b) (m && c) := by
  cases a <;> cases b <;> cases c <;> cases m <;> simp_all [xor]

#print axioms guard_union
#print axioms phase_debt
#print axioms shared_factor
#print axioms dependent_tensor
#print axioms context_restore
#print axioms context_phase
end SubmittedBase
