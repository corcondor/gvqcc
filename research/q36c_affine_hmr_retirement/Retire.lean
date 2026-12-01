import Std
set_option autoImplicit false
namespace Q36cAffineRetire
def x (a b : Bool) : Bool := Bool.xor a b
def parity : List Bool → Bool
 | [] => false
 | h::t => x h (parity t)
theorem retire (v m r d : Bool) (h : v = r) (p : v = d) :
    (false, x (m && v) (m && d)) = (x v r, false) := by
  rw [← h, ← p]
  cases v <;> cases m <;> decide
theorem xor_span (v c : Bool) (xs : List Bool) (h : v = x c (parity xs)) :
    x v (x c (parity xs)) = false := by
  rw [h]; cases c <;> cases parity xs <;> decide
theorem factor_coin (m a b : Bool) :
    x (m && a) (m && b) = (m && x a b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem independent_phase (p m v : Bool) :
    x (x p (m && v)) (m && v) = p := by
  cases p <;> cases m <;> cases v <;> decide
#print axioms retire
#print axioms xor_span
#print axioms factor_coin
#print axioms independent_phase
end Q36cAffineRetire
