import Std
set_option autoImplicit false
namespace VirtualFrame
def bx (a b : Bool) := Bool.xor a b
theorem complement2 (a b f g : Bool) :
    bx (bx a f && bx b g) (a && b) =
      bx (bx (f && b) (a && g)) (f && g) := by
  cases a <;> cases b <;> cases f <;> cases g <;> decide
theorem complement3 (a b c f g h : Bool) :
    bx ((bx a f && bx b g) && bx c h) (a && b && c) =
      bx (bx (bx (f && b && c) (a && g && c)) (a && b && h))
        (bx (bx (bx (f && g && c) (f && b && h)) (a && g && h)) (f && g && h)) := by
  cases a <;> cases b <;> cases c <;> cases f <;> cases g <;> cases h <;> decide
theorem shared2 (a b c t : Bool) :
    bx (bx t (a && b)) (a && c) = bx t (a && bx b c) := by
  cases a <;> cases b <;> cases c <;> cases t <;> decide
theorem shared3 (a b c d p : Bool) :
    bx (bx p (a && b && c)) (a && b && d) = bx p (a && b && bx c d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases p <;> decide
theorem inverse_sandwich {S : Type} (f g h : S → S)
    (inv : ∀ x, g (f x) = x) (comm : ∀ x, h (f x) = f (h x)) :
    ∀ x, g (h (f x)) = h x := by
  intro x
  rw [comm x, inv]
theorem restore_xor (a b : Bool) : bx (bx a b) b = a := by
  cases a <;> cases b <;> decide
#print axioms complement2
#print axioms complement3
#print axioms shared2
#print axioms shared3
#print axioms inverse_sandwich
#print axioms restore_xor
end VirtualFrame
