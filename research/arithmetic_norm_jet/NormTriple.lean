import Lean
open Lean.Grind
variable {R : Type} [Lean.Grind.CommRing R]
theorem triple_norm_denominator (hc : (1:R)+1=0)
    (x y z xb yb zb u : R) (hx : x*xb=u) (hy : y*yb=u) (hz : z*zb=u) :
    (u+(x+y+z)*(xb+yb+zb))*(x*y*z)=u*(x+y)*(y+z)*(z+x) := by
  grind
theorem triple_norm_e2 (x y z xb yb zb u : R)
    (hx : x*xb=u) (hy : y*yb=u) (hz : z*zb=u) :
    (xb+yb+zb)*(x*y*z)=u*(x*y+x*z+y*z) := by grind
theorem triple_cube_sum (hc : (1:R)+1=0) (x y z : R) :
    x*x*x+y*y*y+z*z*z+(x+y+z)*(x+y+z)*(x+y+z) =
    (x+y+z)*(x*y+x*z+y*z)+x*y*z := by grind
#print axioms triple_norm_denominator
#print axioms triple_norm_e2
#print axioms triple_cube_sum
