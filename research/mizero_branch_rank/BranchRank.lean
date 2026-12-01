import Lean
set_option autoImplicit false
namespace BranchRank
def fredkin (c a b : Bool) : Bool × Bool :=
  let d := c && (a != b)
  (a != d, b != d)
theorem fredkin_as_shear (c a b : Bool) :
    fredkin c a b = (if c then (b,a) else (a,b)) := by
  cases c <;> cases a <;> cases b <;> decide
theorem shear_involution (c a b : Bool) :
    fredkin c (fredkin c a b).1 (fredkin c a b).2 = (a,b) := by
  cases c <;> cases a <;> cases b <;> decide
theorem product_same (a : Bool) : (a && a) = a := by
  cases a <;> decide
theorem product_complement (a : Bool) : (a && !a) = false := by
  cases a <;> decide
def cross (a b : Bool) : Nat := if a != b then 1 else 0
theorem four_branch_cut (a b c d : Bool) :
    cross a b + cross a c + cross a d + cross b c + cross b d + cross c d ≤ 4 := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem dead_guard (x y : Bool) : (if false then x else y) = y := rfl
#print axioms fredkin_as_shear
#print axioms shear_involution
#print axioms product_same
#print axioms product_complement
#print axioms four_branch_cut
#print axioms dead_guard
end BranchRank
