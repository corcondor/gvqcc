import Std
set_option autoImplicit false
namespace CarryArchitecture

def bx (a b : Bool) : Bool := Bool.xor a b
def maj (a b c : Bool) : Bool := bx (a && b) (bx (a && c) (b && c))
theorem pivot_a (a b c : Bool) :
    maj a b c = bx a (bx a b && bx a c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem pivot_c (a b c : Bool) :
    maj a b c = bx c (bx c a && bx c b) := by
  cases a <;> cases b <;> cases c <;> decide
theorem dirty_carry_equivalence (a b c d : Bool) :
    bx d (bx c (bx c a && bx c b)) =
      bx d (bx a (bx a b && bx a c)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem gauge_sum (a b c : Bool) :
    bx (bx (bx a b) (bx a c)) a = bx (bx a b) c := by
  cases a <;> cases b <;> cases c <;> decide
theorem gauge_next (a b c next : Bool) :
    bx (maj a b c) next = bx (bx a (bx a b && bx a c)) next := by
  rw [pivot_a]
theorem measured_gauge (m c a : Bool) :
    bx (m && bx c a) (m && a) = (m && c) := by
  cases m <;> cases c <;> cases a <;> decide
theorem clean_hmr_product (m a b : Bool) :
    bx (m && a && b) (m && (a && b)) = false := by
  cases m <;> cases a <;> cases b <;> decide

def z (a : Bool) : Int := if a then 1 else 0
theorem quadratic_phase_tensor (a b : Bool) :
    2*z (a && b) = z a + z b - z (bx a b) := by
  cases a <;> cases b <;> decide
theorem cubic_phase_tensor (a b c : Bool) :
    4*z (a && b && c) =
      z a + z b + z c - z (bx a b) - z (bx a c) -
      z (bx b c) + z (bx (bx a b) c) := by
  cases a <;> cases b <;> cases c <;> decide
#print axioms pivot_a
#print axioms dirty_carry_equivalence
#print axioms gauge_sum
#print axioms gauge_next
#print axioms measured_gauge
#print axioms clean_hmr_product
#print axioms quadratic_phase_tensor
#print axioms cubic_phase_tensor
end CarryArchitecture
