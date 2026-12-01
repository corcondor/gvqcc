import Std
set_option autoImplicit false
namespace Rithvik890Branch
def bx (a b : Bool) : Bool := Bool.xor a b

theorem guarded_xor (g u v t : Bool) :
    bx (bx t (g && u)) (g && v) = bx t (g && bx u v) := by
  cases g <;> cases u <;> cases v <;> cases t <;> decide

theorem reused_product (g a b w t : Bool) (h : w = (a && b)) :
    bx t (g && w) = bx t (g && a && b) := by
  rw [h]
  cases g <;> cases a <;> cases b <;> cases t <;> decide

theorem reused_xor (g a b u v t : Bool) (h : bx u v = (a && b)) :
    bx (bx t (g && u)) (g && v) = bx t (g && a && b) := by
  rw [guarded_xor, h]
  cases g <;> cases a <;> cases b <;> cases t <;> decide

theorem phase_xor (g u v c p : Bool) :
    bx (bx p (g && u && c)) (g && v && c) =
    bx p (g && bx u v && c) := by
  cases g <;> cases u <;> cases v <;> cases c <;> cases p <;> decide

theorem phase_self (g c p : Bool) :
    bx p (g && c && c) = bx p (g && c) := by
  cases g <;> cases c <;> cases p <;> decide

theorem branch_join (g old new : Bool) :
    bx old (g && bx old new) = (if g then new else old) := by
  cases g <;> cases old <;> cases new <;> decide

theorem reset_value (g q : Bool) :
    bx q (g && q) = (if g then false else q) := by
  cases g <;> cases q <;> decide

theorem distribute (a b c : Bool) :
    (a && bx b c) = bx (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem paid_nonincrease (g : Bool) :
    (0 : Nat) ≤ (if g then 1 else 0) := by
  cases g <;> decide

#print axioms guarded_xor
#print axioms reused_product
#print axioms reused_xor
#print axioms phase_xor
#print axioms phase_self
#print axioms branch_join
#print axioms reset_value
#print axioms distribute
#print axioms paid_nonincrease
end Rithvik890Branch
