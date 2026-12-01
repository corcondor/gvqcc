import Std
namespace RelationForest
def bx (a b : Bool) := Bool.xor a b
theorem three_channel (a b u v : Bool) :
    bx (bx (a && u && v) (b && u && v)) ((bx a b) && u && v) = false := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide
theorem shared_update (a b u v x y z : Bool) :
    bx (bx (a && bx x (u && v)) (b && bx y (u && v)))
      (bx a b && bx z (u && v)) =
    bx (bx (a && x) (b && y)) (bx a b && z) := by
  cases a <;> cases b <;> cases u <;> cases v <;> cases x <;> cases y <;> cases z <;> decide
theorem paired_downdate_cost (a b c d : Nat) (ha : a ≥ 1) (hb : b ≥ 1) (h : d ≤ c+1) :
    (a-1)+(b-1)+d < a+b+c := by omega
#print axioms three_channel
#print axioms shared_update
#print axioms paired_downdate_cost
end RelationForest
