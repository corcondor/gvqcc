import Std
set_option autoImplicit false
namespace Q36aCut
def bx (a b : Bool) : Bool := Bool.xor a b
def bit (a : Bool) : Nat := if a then 1 else 0
theorem ccx_affine_if_active (p a t : Bool) (h : p = true → a = true) :
    bx t (p && a) = bx t p := by
  cases p <;> cases a <;> cases t <;> simp_all [bx]
theorem zero_chain_step (p a t : Bool) (h : p = true → a = false) :
    bx t (p && !a) = bx t p := by
  cases p <;> cases a <;> cases t <;> simp_all [bx]
theorem hmr_debt_step (m p a : Bool) (h : p = true → a = false) :
    bx (m && p) (m && p && !a) = false := by
  cases m <;> cases p <;> cases a <;> simp_all [bx]
theorem phase_constant (a b c : Bool) (h : c = true) :
    (a && b && c) = (a && b) := by
  subst c
  cases a <;> cases b <;> decide
theorem phase_zero (g a b c : Bool) (h : g = true → (a && b && c) = false) :
    (g && a && b && c) = false := by
  cases g <;> cases a <;> cases b <;> cases c <;> simp_all
theorem cubic_factor (a b c d : Bool) :
    bx (a && b && c) (a && b && d) = (a && b && bx c d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem guard_xor_cost (a b : Bool) :
    bit a + bit b = bit (bx a b) + 2 * bit (a && b) := by
  cases a <;> cases b <;> decide
theorem measured_paid_delta : (1294907207 : Nat) = 1294870359 + 36848 := by decide
#print axioms ccx_affine_if_active
#print axioms zero_chain_step
#print axioms hmr_debt_step
#print axioms phase_constant
#print axioms phase_zero
#print axioms cubic_factor
#print axioms guard_xor_cost
#print axioms measured_paid_delta
end Q36aCut
