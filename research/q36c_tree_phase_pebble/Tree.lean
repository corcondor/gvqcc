import Std
namespace PhaseTree
def bx (a b : Bool) := Bool.xor a b
theorem conjunction_split (a b c : Bool) : ((a && b) && c) = (a && (b && c)) := by
  cases a <;> cases b <;> cases c <;> decide
theorem hmr_repay (a b m p : Bool) :
    bx (bx p (m && (a && b))) (m && (a && b)) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide
theorem subtree_cover (a b c d : Bool) :
    ((a && b) && (c && d)) = (a && (b && (c && d))) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem conditional_cost (a b : Nat) :
    a * 2 + b = b + a * 2 := by omega
#print axioms conjunction_split
#print axioms hmr_repay
#print axioms subtree_cover
#print axioms conditional_cost
end PhaseTree
