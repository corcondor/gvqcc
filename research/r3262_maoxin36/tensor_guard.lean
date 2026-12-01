import Std
set_option warningAsError true
namespace TensorGuard
abbrev V := Bool × Bool × Bool
def add (x y : V) : V :=
  (x.1 != y.1, x.2.1 != y.2.1, x.2.2 != y.2.2)
def zero : V := (false,false,false)
def e1 : V := (true,false,false)
def e2 : V := (false,true,false)
def swapA (g : Bool) (x : V) : V :=
  if g then (x.2.1,x.1,x.2.2) else x
def swapB (g : Bool) (x : V) : V :=
  if g then (x.2.2,x.2.1,x.1) else x
def cycleF (x : V) : V := (x.2.2,x.1,x.2.1)
def cycleB (x : V) : V := (x.2.1,x.2.2,x.1)
def three (a b : Bool) (x : V) : V :=
  swapA b (swapB (a != b) (swapA a x))
theorem concrete_three_swap (a b x y z : Bool) :
  three a b (x,y,z) =
    (if a == b then (x,y,z) else if a then cycleF (x,y,z) else cycleB (x,y,z)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> cases z <;> decide
def adjacent (a b c d : Bool) : Prop := a = c ∨ b = d
theorem three_codes (a b c d e f : Bool) :
    adjacent a b c d ∨ adjacent a b e f ∨ adjacent c d e f := by
  unfold adjacent
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> decide
def independentDeltas (f g : V → V) : Prop :=
  add (f e1) (g e1) ≠ zero ∧
  add (f e2) (g e2) ≠ zero ∧
  add (f e1) (g e1) ≠ add (f e2) (g e2)
theorem three_branch_deltas :
    independentDeltas id cycleF ∧
    independentDeltas id cycleB ∧
    independentDeltas cycleF cycleB := by
  unfold independentDeltas add e1 e2 zero cycleF cycleB id
  decide
theorem single_product_obstruction (d1 d2 v : V)
    (h1 : d1 = zero ∨ d1 = v) (h2 : d2 = zero ∨ d2 = v)
    (n1 : d1 ≠ zero) (n2 : d2 ≠ zero) : d1 = d2 := by
  rcases h1 with h | h
  · exact False.elim (n1 h)
  · rcases h2 with k | k
    · exact False.elim (n2 k)
    · exact h.trans k.symm
#print axioms concrete_three_swap
#print axioms three_codes
#print axioms three_branch_deltas
#print axioms single_product_obstruction
end TensorGuard
