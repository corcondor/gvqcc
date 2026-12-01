import Std
set_option autoImplicit false
namespace GuardLUT

theorem guard_effect (g t p : Bool)
    (h : (g && t) = true → p = true) :
    (g && t) = ((g && p) && t) := by
  cases g <;> cases t <;> cases p <;> simp_all

theorem guard_ccx (g a b z p : Bool)
    (h : (g && (a && b)) = true → p = true) :
    Bool.xor z (g && (a && b)) =
      Bool.xor z ((g && p) && (a && b)) := by
  rw [← guard_effect g (a && b) p h]

theorem guard_ccz (g a b c s p : Bool)
    (h : (g && (a && b && c)) = true → p = true) :
    Bool.xor s (g && (a && b && c)) =
      Bool.xor s ((g && p) && (a && b && c)) := by
  rw [← guard_effect g (a && b && c) p h]

def shear (c a b : Bool) : Bool × Bool :=
  let d := c && Bool.xor a b
  (Bool.xor a d, Bool.xor b d)

theorem guard_swap (g c a b p : Bool)
    (h : (g && (c && Bool.xor a b)) = true → p = true) :
    shear (g && c) a b = shear ((g && p) && c) a b := by
  cases g <;> cases c <;> cases a <;> cases b <;> cases p <;> simp_all [shear]

def bit (g : Bool) : Nat := if g then 1 else 0

theorem exact_saving (g p : Bool) :
    bit g = bit (g && p) + bit (g && !p) := by
  cases g <;> cases p <;> decide

theorem disjoint_guard (a b t : Bool) :
    (a && (b && t)) = (b && (a && t)) := by
  cases a <;> cases b <;> cases t <;> rfl

#print axioms guard_effect
#print axioms guard_ccx
#print axioms guard_ccz
#print axioms guard_swap
#print axioms exact_saving
#print axioms disjoint_guard
end GuardLUT
