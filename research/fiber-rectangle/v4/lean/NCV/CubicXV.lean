import Mathlib.Data.Rat.Defs
/-! Exact rational checks in lower.tex. These do not formalize the matrix
compression lemma or the reduction to randomized readouts. -/
set_option autoImplicit false
namespace NCV.CubicXV
def alpha : Rat := 64 / 25
def radius : Rat := 23537 / 100000
def f (x : Rat) := 3*x^2/2 + 3*alpha*x^3/4
def slope (x : Rat) := 3*x + 9*alpha*x^2/4
def check : Nat → Rat → Rat → Rat → Rat → Bool
  | 0, _, A, _, _ => decide (A = 43065771026207 / 398297088000000 ∧ A < 108125 / 1000000 ∧ 108125 / 1000000 < f radius)
  | m+1, b, A, B, C =>
    let k := (2*B+C)/(2*b^2)
    let L := 2*B+C-2*k
    let M := 6*C*(1+1/b)
    let margin : Rat := match m with
      | 4 => 2
      | 3 => 8
      | 0 => 8
      | _ => 9
    decide (0 < B ∧ 0 < C ∧ 0 < 2*B-2*C/(3*b) ∧
      (L-M/3)^2 + margin < (2*B+C)*(2*B-2*C/(3*b))) &&
      check m (b+1) (A+(2*B/3-2*C/(9*b))/b^2) (B+(-B+C+C/b+k)/b^2)
        (C-(3+2/b)*C/b^2)
set_option maxRecDepth 10000 in
set_option maxHeartbeats 1000000 in
theorem recurrence : check 5 4 0 1 alpha = true := by decide +kernel
set_option maxRecDepth 10000 in
theorem tangent : 1/5000 < (2/9 - f radius + radius*slope radius -
    ((2+alpha)/3+slope radius)^2 / (4*(2+alpha))) := by decide +kernel
set_option maxRecDepth 10000 in
theorem success : 1 / (1+3*radius) = 100000 / 170611 ∧ (5861:Rat)/10000 < 100000 / 170611 := by decide +kernel
end NCV.CubicXV
