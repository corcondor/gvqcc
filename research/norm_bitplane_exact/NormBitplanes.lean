import Lean
open Lean.Grind
set_option warningAsError true

theorem digit_reconstruction : ∀ c : Fin 36,
    c.val = c.val % 2 + 2 * (c.val / 2 % 2) + 4 * (c.val / 4 % 2) +
      8 * (c.val / 8 % 2) + 16 * (c.val / 16 % 2) + 32 * (c.val / 32 % 2) := by decide

theorem binary_factor_step : ∀ c : Fin 36,
    c.val = (c.val % 2) + 2 * (c.val / 2) := by decide

def ibit (b : Bool) : Nat := if b then 1 else 0
theorem sat5_prefix_digits : ∀ c : Fin 36,
    let n := min c.val 5
    let a := decide (1 ≤ n)
    let b := decide (2 ≤ n)
    let d := decide (3 ≤ n)
    let e := decide (4 ≤ n)
    let f := decide (5 ≤ n)
    n = ibit ((((a != b) != d) != e) != f) + 2 * ibit (b != e) + 4 * ibit e := by decide
theorem hmr_local (a b m : Bool) : ((a && b && m) != (a && b && m)) = false := by
  cases a <;> cases b <;> cases m <;> decide
variable {R : Type} [Lean.Grind.CommRing R]
theorem quartic_vandermonde (hc : (1:R) + 1 = 0) (x y z w : R) :
    let s := x+y+z+w
    let e2 := x*y+x*z+x*w+y*z+y*w+z*w
    let e3 := x*y*z+x*y*w+x*z*w+y*z*w
    let e4 := x*y*z*w
    s*s*e4+s*e2*e3+e3*e3 = (x+y)*(x+z)*(x+w)*(y+z)*(y+w)*(z+w) := by
  grind
#print axioms digit_reconstruction
#print axioms binary_factor_step
#print axioms sat5_prefix_digits
#print axioms hmr_local
#print axioms quartic_vandermonde
