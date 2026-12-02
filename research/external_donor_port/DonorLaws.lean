import Std
namespace ExternalDonorPort
theorem measureFirst (a b t m : Bool) :
    (m && Bool.xor t (a && b)) = Bool.xor (m && t) (m && a && b) := by
  cases a <;> cases b <;> cases t <;> cases m <;> decide
theorem phaseSandwich (a b c t : Bool) :
    Bool.xor (c && t) (c && Bool.xor t (a && b)) = (a && b && c) := by
  cases a <;> cases b <;> cases c <;> cases t <;> decide
theorem commonControl (a b c : Bool) :
    Bool.xor (a && b) (a && c) = (a && Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem dirtyEcho (a b t u : Bool) :
    Bool.xor (Bool.xor u t) (Bool.xor t (a && b)) = Bool.xor u (a && b) := by
  cases a <;> cases b <;> cases t <;> cases u <;> decide
#print axioms measureFirst
#print axioms phaseSandwich
#print axioms commonControl
#print axioms dirtyEcho
end ExternalDonorPort
