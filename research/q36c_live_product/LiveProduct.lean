import Std
set_option autoImplicit false
namespace Q36cLiveProduct
def bx (a b : Bool) : Bool := Bool.xor a b
-- The substitution is valid for each input and each classical guard.
theorem dataReuse (g t a b u v c : Bool)
    (h : (a && b) = bx (bx u v) c) :
    bx t (g && (a && b)) =
      bx (bx (bx t (g && u)) (g && v)) (g && c) := by
  rw [h]
  cases g <;> cases t <;> cases u <;> cases v <;> cases c <;> decide
theorem phaseReuse (g p a b w u v c : Bool)
    (h : (a && b) = bx (bx u v) c) :
    bx p (g && (a && b) && w) =
      bx (bx (bx p (g && u && w)) (g && v && w)) (g && c && w) := by
  rw [h]
  cases g <;> cases p <;> cases w <;> cases u <;> cases v <;> cases c <;> decide
theorem distribute (a b c : Bool) :
    (a && bx b c) = bx (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem squareFree (a : Bool) : (a && a) = a := by cases a <;> decide
theorem complemented (a : Bool) : (a && bx a true) = false := by cases a <;> decide
#print axioms dataReuse
#print axioms phaseReuse
#print axioms distribute
#print axioms squareFree
#print axioms complemented
end Q36cLiveProduct
