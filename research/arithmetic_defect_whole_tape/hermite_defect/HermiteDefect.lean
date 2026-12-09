import Lean
open Lean.Grind
variable {R : Type} [Lean.Grind.CommRing R]
def defect (a b u v : R) : R := a*v+b*u
theorem cancel_value (hc : (1:R)+1=0) (a b : R) :
    (a*b)*a+(a*a)*b=0 := by grind
theorem cancel_derivative (hc : (1:R)+1=0) (a b u v : R) :
    defect a b u v*a+(a*b)*u+(a*a)*v=0 := by
  unfold defect
  grind
theorem alternate_derivative (hc : (1:R)+1=0) (a b : R) :
    b*a+a*b=0 := by grind
theorem same_pivot_det (a l : R) :
    (l*l)*(a*a)=a*a*l*l := by grind
theorem alternate_pivot_det (hc : (1:R)+1=0) (a b c l : R) :
    (c*l+a*b)*(a*l)+(a*a)*(b*l)=a*c*l*l := by grind
structure Jet (R : Type) where
  val : R
  der : R
def jadd (x y : Jet R) : Jet R := ⟨x.val+y.val,x.der+y.der⟩
def jmul (x y : Jet R) : Jet R :=
  ⟨x.val*y.val,x.val*y.der+x.der*y.val⟩
theorem jet_assoc (x y z : Jet R) :
    jmul (jmul x y) z = jmul x (jmul y z) := by
  cases x; cases y; cases z
  unfold jmul
  congr 1 <;> grind
theorem jet_distrib (x y z : Jet R) :
    jmul x (jadd y z) = jadd (jmul x y) (jmul x z) := by
  cases x; cases y; cases z
  unfold jmul jadd
  congr 1 <;> grind
theorem composed_jet_row (a b c d e f x y : Jet R) :
  jadd (jmul a (jadd (jmul c x) (jmul d y)))
       (jmul b (jadd (jmul e x) (jmul f y))) =
  jadd (jmul (jadd (jmul a c) (jmul b e)) x)
       (jmul (jadd (jmul a d) (jmul b f)) y) := by
  cases a; cases b; cases c; cases d; cases e; cases f; cases x; cases y
  unfold jadd jmul
  congr 1 <;> grind
theorem parity_product (hc : (1:R)+1=0) (a b c d x : R) :
  (a*a+x*b*b)*(c*c+x*d*d) =
   (a*c+x*b*d)*(a*c+x*b*d)+x*(a*d+b*c)*(a*d+b*c) := by grind
#print axioms cancel_value
#print axioms cancel_derivative
#print axioms alternate_pivot_det
#print axioms jet_assoc
#print axioms jet_distrib
#print axioms composed_jet_row
#print axioms parity_product
