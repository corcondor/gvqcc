import Std
set_option autoImplicit false
namespace GuardedRing
def bx (a b : Bool) := Bool.xor a b
theorem guard_distribute (g a b : Bool) :
    (g && bx a b) = bx (g && a) (g && b) := by
  cases g <;> cases a <;> cases b <;> decide
theorem mask_product (g a b : Bool) :
    ((g && a) && (g && b)) = (g && a && b) := by
  cases g <;> cases a <;> cases b <;> decide
theorem split_guard (g h p : Bool) :
    bx (g && h && p) (g && !h && p) = (g && p) := by
  cases g <;> cases h <;> cases p <;> decide
theorem branch_data (g a b p t : Bool)
    (h : (g && a && b) = (g && p)) :
    bx t (g && a && b) = bx t (g && p) := by rw [h]
theorem phase_substitute (g a b c p : Bool)
    (h : (g && a && b) = (g && p)) :
    (g && a && b && c) = (g && p && c) := by
  exact congrArg (fun x => x && c) h
theorem swap_delta (g a u v p : Bool)
    (h : (g && a && bx u v) = (g && p)) :
    (bx u (g && a && bx u v), bx v (g && a && bx u v)) =
    (bx u (g && p), bx v (g && p)) := by rw [h]
theorem restore_known_zero (g a : Bool) : (a && !g) = false ↔ (a = false ∨ g = true) := by
  cases a <;> cases g <;> decide
#print axioms guard_distribute
#print axioms mask_product
#print axioms split_guard
#print axioms branch_data
#print axioms phase_substitute
#print axioms swap_delta
#print axioms restore_known_zero
end GuardedRing
