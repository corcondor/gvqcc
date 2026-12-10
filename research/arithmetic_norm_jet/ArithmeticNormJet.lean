import Lean
open Lean.Grind
def ibit (b : Bool) : Int := if b then 1 else 0
def delta2 (n : Int) : Int := (n-n*n)/2
def cnt (a b c : Bool) : Int := ibit a + ibit (a && b) + ibit ((a && b) && c)
theorem arithmetic_second_digit :
    ∀ n : Fin 36, delta2 (Int.ofNat n.val) % 2 = (Int.ofNat n.val / 2) % 2 := by decide
theorem learned_gate (a b c : Bool) :
    cnt a b c % 2 = ibit ((a != (a && b)) != ((a && b) && c)) ∧
    delta2 (cnt a b c) % 2 = ibit (a && b) ∧
    (cnt a b c = 3) = (((a && b) && c) = true) := by
  cases a <;> cases b <;> cases c <;> decide
theorem compressor (a b c : Bool) :
    delta2 (ibit a + ibit b + ibit c) % 2 = ibit (a != ((a != b) && (a != c))) := by
  cases a <;> cases b <;> cases c <;> decide
theorem hmr_cancel (a b m : Bool) :
    ((a && b && m) != (a && b && m)) = false := by
  cases a <;> cases b <;> cases m <;> decide
variable {R : Type} [Lean.Grind.CommRing R]
theorem norm_pair_cross (x y xb yb u : R)
    (hx : x*xb=u) (hy : y*yb=u) :
    (xb+yb)*(x*y) = u*(x+y) := by grind
theorem char2_quadratic (hc : (1:R)+1=0) (x y : R) :
    x*x+(x+y)*x+x*y=0 := by grind
theorem norm_pair_normalized (hc : (1:R)+1=0) (s z : R) :
    s*z+(s*z+s) = s := by grind
structure Jet (R : Type) where
  v : R
  d : R
def jetMul (x y : Jet R) : Jet R := ⟨x.v*y.v,x.v*y.d+x.d*y.v⟩
theorem jetMul_assoc (x y z : Jet R) :
    jetMul (jetMul x y) z = jetMul x (jetMul y z) := by
  cases x; cases y; cases z
  unfold jetMul
  congr 1 <;> grind
#print axioms arithmetic_second_digit
#print axioms learned_gate
#print axioms compressor
#print axioms hmr_cancel
#print axioms norm_pair_cross
#print axioms char2_quadratic
#print axioms norm_pair_normalized
#print axioms jetMul_assoc
