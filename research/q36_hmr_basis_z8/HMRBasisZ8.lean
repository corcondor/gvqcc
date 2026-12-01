import Std
set_option warningAsError true
namespace HMRBasisZ8

def bx (a b : Bool) : Bool := a != b
def b8 (a : Bool) : BitVec 3 := if a then 1 else 0

-- A reversible change of measurement coordinates must use the dual
-- linear change of the classical outcome labels.
theorem measurement_shear (a b m n : Bool) :
    bx (m && bx a b) (n && b) = bx (m && a) (bx m n && b) := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide

theorem shear_involution (a b : Bool) : bx (bx a b) b = a := by
  cases a <;> cases b <;> decide

theorem latch_fusion (g h a b : Bool) :
    bx (g && a) (h && b) = bx (bx g h && b) (g && bx a b) := by
  cases g <;> cases h <;> cases a <;> cases b <;> decide

theorem controlled_s (a b : Bool) :
    b8 a + b8 b - b8 (bx a b) = 2 * b8 (a && b) := by
  cases a <;> cases b <;> decide

theorem temporal_product_bridge (a b c d : Bool)
    (h : (a && b) = bx c d) :
    b8 a + b8 b - b8 (bx a b) - 2 * b8 c - 2 * b8 d =
    4 * b8 (c && d) := by
  rw [controlled_s, h]
  cases c <;> cases d <;> decide

theorem guarded_bridge (a b c d g : Bool)
    (h : (a && b) = bx c d) :
    b8 (g && a) + b8 (g && b) - b8 (g && bx a b) -
      2 * b8 (g && c) - 2 * b8 (g && d) = 4 * b8 (g && c && d) := by
  cases g with
  | false => cases a <;> cases b <;> cases c <;> cases d <;> decide
  | true => simpa using temporal_product_bridge a b c d h

theorem three_t_cost (n : Nat) (h : 0 < n) :
    3 * n < 4 * n := by omega

#print axioms measurement_shear
#print axioms shear_involution
#print axioms latch_fusion
#print axioms controlled_s
#print axioms temporal_product_bridge
#print axioms guarded_bridge
#print axioms three_t_cost
end HMRBasisZ8
