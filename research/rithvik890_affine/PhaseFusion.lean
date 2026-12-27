import Std
set_option autoImplicit false
namespace Rithvik890Transfer
def bx (a b : Bool) : Bool := Bool.xor a b
theorem phase_derivative (g a b t l p : Bool) :
    bx (bx p (g && t && l)) (g && bx t (g && a && b) && l) =
      bx p (g && a && b && l) := by
  cases g <;> cases a <;> cases b <;> cases t <;> cases l <;> cases p <;> decide
theorem phase_pair (g a b u v p : Bool) :
    bx (bx p (g && a && b && u)) (g && a && b && v) =
      bx p (g && a && b && bx u v) := by
  cases g <;> cases a <;> cases b <;> cases u <;> cases v <;> cases p <;> decide
theorem common_factor (g a b c t : Bool) :
    bx (bx t (g && a && b)) (g && a && c) =
      bx t (g && a && bx b c) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases t <;> decide
theorem multi_output (g a b x y : Bool) :
    bx (bx (bx y (g && x)) (g && bx x (g && a && b))) false =
      bx y (g && a && b) := by
  cases g <;> cases a <;> cases b <;> cases x <;> cases y <;> decide
theorem affine_pair_product (a b l : Bool) :
    (a && bx a b && l) = bx (a && l) (a && b && l) := by
  cases a <;> cases b <;> cases l <;> decide
theorem affine_complement (a b l : Bool) :
    (!a && b && l) = bx (b && l) (a && b && l) := by
  cases a <;> cases b <;> cases l <;> decide
theorem strip_pair (a b l c u v : Bool) :
    (a && b && bx (bx (bx l c) (u && a)) (v && b)) =
      bx (a && b && l) (a && b && bx (bx c u) v) := by
  cases a <;> cases b <;> cases l <;> cases c <;> cases u <;> cases v <;> decide
theorem transport_cx (a b k : Bool) : bx (bx b (k && a)) (k && a) = b := by
  cases a <;> cases b <;> cases k <;> decide
theorem exact_width : (840 : Nat) + 50 = 890 := by decide
theorem cost_nonincrease (g : Bool) : (if g then 1 else 0 : Nat) ≤ (if g then 2 else 0) := by
  cases g <;> decide
#print axioms phase_derivative
#print axioms phase_pair
#print axioms common_factor
#print axioms multi_output
#print axioms affine_pair_product
#print axioms affine_complement
#print axioms strip_pair
#print axioms transport_cx
#print axioms exact_width
#print axioms cost_nonincrease
end Rithvik890Transfer
