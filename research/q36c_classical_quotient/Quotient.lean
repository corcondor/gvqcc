import Std
set_option autoImplicit false
namespace Q36cClassicalQuotient
def x (a b : Bool) : Bool := Bool.xor a b
-- Exact decomposition of the classical-only part of a bilinear gate.
theorem split_prod (a b c d : Bool) :
    (x a c && x b d) = x (x (a && b) (x (a && d) (b && c))) (c && d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
-- If two quantum residuals coincide, their XOR difference is classical.
theorem equal_residual (q c d : Bool) :
    (x q c && x q d) = (x q c && !(x c d)) := by
  cases q <;> cases c <;> cases d <;> decide
theorem equal_residual_phase (q c d z : Bool) :
    (x q c && x q d && z) = (x q c && z && !(x c d)) := by
  cases q <;> cases c <;> cases d <;> cases z <;> decide
-- A linear relation over the quotient by classical functions lowers degree 3 to 2.
theorem triple_residual (u v a b c : Bool) :
    (x u a && x v b && x (x u v) c) =
      (x u a && x v b && x (x a b) c) := by
  cases u <;> cases v <;> cases a <;> cases b <;> cases c <;> decide
theorem shadow_cx (u v a b g : Bool) :
    x (x u a) (g && x v b) = x (x u (g && v)) (x a (g && b)) := by
  cases u <;> cases v <;> cases a <;> cases b <;> cases g <;> decide
theorem shadow_reset (q c g : Bool) :
    (!(g) && x q c) = x (!(g) && q) (!(g) && c) := by
  cases q <;> cases c <;> cases g <;> decide
#print axioms split_prod
#print axioms equal_residual
#print axioms equal_residual_phase
#print axioms triple_residual
#print axioms shadow_cx
#print axioms shadow_reset
end Q36cClassicalQuotient
