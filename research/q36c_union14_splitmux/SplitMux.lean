import Std
set_option autoImplicit false
namespace SplitMux

def x (a b : Bool) : Bool := Bool.xor a b
def write (g a b : Bool) : Bool := if g then b else a

-- Entry guard p is latched. The two writes may commute only when
-- y, p and t refer to distinct physical bits.
def oldSplit (p t y : Bool) : Bool × Bool :=
  (write p p (p && !y), write p t (x t y))
def newSplit (p t y : Bool) : Bool × Bool :=
  let r := p && !y
  (r, x (x t p) r)
theorem split (p t y : Bool) : oldSplit p t y = newSplit p t y := by
  cases p <;> cases t <;> cases y <;> decide
theorem split_outer (e p t y : Bool) :
    (if e then oldSplit p t y else (p,t)) =
    (if e then newSplit p t y else (p,t)) := by
  rw [split]
theorem mux (g t y k : Bool) :
    write g t (x k y) = x (write g (x t y) k) y := by
  cases g <;> cases t <;> cases y <;> cases k <;> decide
theorem mux_outer (e g t y k : Bool) :
    write e t (write g t (x k y)) =
    write e t (x (write g (x t y) k) y) := by
  rw [mux]
theorem constant_scope (g t k : Bool) :
    write g t (write g t k) = write g t k := by
  cases g <;> cases t <;> cases k <;> decide
-- Any equal-histogram sequence can differ on a first-winner reduction.
def firstWinner (a _b : Bool) : Bool := a
theorem tie_order_not_implied :
    firstWinner false true ≠ firstWinner true false := by decide
#print axioms split
#print axioms split_outer
#print axioms mux
#print axioms mux_outer
#print axioms constant_scope
#print axioms tie_order_not_implied
end SplitMux
