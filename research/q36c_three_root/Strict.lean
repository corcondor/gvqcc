import Std
set_option autoImplicit false
namespace ThreeRootStrict
def bx (a b : Bool) := Bool.xor a b
-- The first two roots are the lending guards. A borrowed coordinate
-- can enter the residual product only if it is zero on their joint support.
theorem guarded_step (r s w p z : Bool)
    (h : (r && s && w) = false) :
    (r && s && bx w (p && z)) = (r && s && p && z) := by
  cases r <;> cases s <;> cases w <;> cases p <;> cases z <;> first | decide | contradiction
theorem third_root (r s t u v : Bool) :
    (r && s && ((t && u) && v)) = (r && s && t && u && v) := by
  cases r <;> cases s <;> cases t <;> cases u <;> cases v <;> decide
theorem restore_before_measure (w p m : Bool) :
    (m && bx (bx w p) p) = (m && w) := by
  cases w <;> cases p <;> cases m <;> decide
theorem destructive_debt (w p m : Bool) :
    bx (m && bx w p) (m && p) = (m && w) := by
  cases w <;> cases p <;> cases m <;> decide
theorem phase_sum (m u v : Bool) :
    (m && bx u v) = bx (m && u) (m && v) := by
  cases m <;> cases u <;> cases v <;> decide
theorem plane_transport (a b c : Bool) :
    bx (a && b) (a && c) = (a && bx b c) := by
  cases a <;> cases b <;> cases c <;> decide
-- Conditional costs in half-paid units. Outer guard contributes another 1/2.
theorem budget : (63 - 62 : Nat) = 1 ∧ (57 - 56 : Nat) = 1 ∧ (75 - 74 : Nat) = 1 := by decide
theorem cell_counts : 4026 * 11 = (44286 : Nat) ∧ 32 * 12 = 384 := by decide
#print axioms guarded_step
#print axioms third_root
#print axioms restore_before_measure
#print axioms destructive_debt
#print axioms phase_sum
#print axioms plane_transport
#print axioms budget
#print axioms cell_counts
end ThreeRootStrict
