import Std
namespace FieldForest
def bx (a b : Bool) := Bool.xor a b
theorem union_phase (a b : Bool) : (a || b) = bx (bx a b) (a && b) := by
  cases a <;> cases b <;> decide
theorem retained_flag (a b : Bool) : (a || b) = bx a ((!a) && b) := by
  cases a <;> cases b <;> decide
theorem phase_repay (a b m p : Bool) :
    bx (bx p (m && (a && b))) (m && (a && b)) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide
theorem dual_share (x y m n : Bool) :
    bx (m && x && y) (n && x && y) = (bx m n && x && y) := by
  cases x <;> cases y <;> cases m <;> cases n <;> decide
theorem shift_expand (a b u v : Bool) :
    (bx a u && bx b v) = bx (bx (a && b) (a && v)) (bx (u && b) (u && v)) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide
theorem anchor_cost (n k : Nat) (h : k ≤ n) : k + (n-k) = n := by omega
#print axioms union_phase
#print axioms retained_flag
#print axioms phase_repay
#print axioms dual_share
#print axioms shift_expand
#print axioms anchor_cost
end FieldForest
