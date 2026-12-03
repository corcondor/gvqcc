import Std
set_option autoImplicit false
namespace Commuting
def x (a b : Bool) : Bool := Bool.xor a b
def guardedX (g t : Bool) : Bool := x t g
def guardedCX (g a t : Bool) : Bool := x t (g && a)
def guardedCCX (g a b t : Bool) : Bool := x t (g && a && b)
theorem xx (g t : Bool) : guardedX g (guardedX g t) = t := by
  cases g <;> cases t <;> decide
theorem cxcx (g a t : Bool) : guardedCX g a (guardedCX g a t) = t := by
  cases g <;> cases a <;> cases t <;> decide
theorem shared_target (g h a b t : Bool) :
    guardedCX g a (guardedCX h b t) = guardedCX h b (guardedCX g a t) := by
  cases g <;> cases h <;> cases a <;> cases b <;> cases t <;> decide
theorem shared_target_ccx (g h a b c t : Bool) :
    guardedCX g a (guardedCCX h b c t) = guardedCCX h b c (guardedCX g a t) := by
  cases g <;> cases h <;> cases a <;> cases b <;> cases c <;> cases t <;> decide
theorem phase_involution (g a b p : Bool) : x (x p (g && a && b)) (g && a && b) = p := by
  cases g <;> cases a <;> cases b <;> cases p <;> decide
theorem phase_commute (a b p : Bool) : x (x p a) b = x (x p b) a := by
  cases a <;> cases b <;> cases p <;> decide
theorem cancel_across {A : Type} (G H : A → A)
    (inv : ∀ a, G (G a) = a) (comm : ∀ a, G (H a) = H (G a)) (a : A) :
    G (H (G a)) = H a := by
  rw [comm, inv]
theorem reduction : (999877996 - 996547524 : Nat) = 3330472 := by decide
#print axioms xx
#print axioms cxcx
#print axioms shared_target
#print axioms shared_target_ccx
#print axioms phase_involution
#print axioms phase_commute
#print axioms cancel_across
#print axioms reduction
end Commuting
