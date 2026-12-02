import Std
set_option autoImplicit false
namespace GlobalPhase
def bit (b : Bool) : Int := if b then 1 else 0
theorem parity_phase (a b : Bool) (theta : Int) :
    bit (Bool.xor a b) * theta = (bit a + bit b - 2*bit a*bit b)*theta := by
  cases a <;> cases b <;> simp [bit, Bool.xor] <;> omega
theorem affine_compute_undo (a b : Bool) : Bool.xor (Bool.xor a b) b = a := by
  cases a <;> cases b <;> decide
theorem margin_symmetric (e delta tol s : Int)
    (h1 : e + delta + s ≤ tol) (h2 : -(e + delta) + s ≤ tol) :
    e + delta ≤ tol-s ∧ -(e + delta) ≤ tol-s := by omega
#print axioms affine_compute_undo
#print axioms parity_phase
#print axioms margin_symmetric
end GlobalPhase
