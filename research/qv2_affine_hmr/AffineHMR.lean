import Std
set_option autoImplicit false
namespace QV2AffineHMR
def bx (x y : Bool) : Bool := Bool.xor x y
def parity : List Bool → Bool
  | [] => false
  | x :: xs => bx x (parity xs)
theorem affine_erase (a b c m : Bool) :
    (false, bx (m && bx (bx a b) c) (m && bx (bx a b) c)) =
      (bx (bx (bx (bx (bx a b) c) a) b) c, false) := by
  cases a <;> cases b <;> cases c <;> cases m <;> decide
theorem arbitrary_affine_erase (v m p c : Bool) (xs : List Bool)
    (hv : v = bx c (parity xs)) (hp : p = v) :
    (false, bx (m && v) (m && p)) = (bx v (bx c (parity xs)), false) := by
  rw [hp, hv]
  cases c <;> cases parity xs <;> cases m <;> decide
theorem debt_batch (g h a b c : Bool) :
    bx (g && a && b && c) (h && a && b && c) =
      (bx g h && a && b && c) := by
  cases g <;> cases h <;> cases a <;> cases b <;> cases c <;> decide
theorem accounting :
    (65337 : Nat) = 65308 + 29 ∧ (65312 : Nat) = 65308 + 4 ∧
    (333684 : Nat) = 333683 + 1 ∧ (58413215 : Nat) = 58413192 + 23 := by decide
#print axioms affine_erase
#print axioms arbitrary_affine_erase
#print axioms debt_batch
#print axioms accounting
end QV2AffineHMR
