import Std
namespace JointAdjoint
def bx (a b : Bool) := Bool.xor a b
theorem linear_debt (m a b : Bool) :
    (m && bx a b) = bx (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem shared_prefix (a b c m n : Bool) :
    bx (m && a && b) (n && a && c) = (a && bx (m && b) (n && c)) := by
  cases a <;> cases b <;> cases c <;> cases m <;> cases n <;> decide
theorem phase_compose (p x y : Bool) :
    bx (bx p x) y = bx p (bx x y) := by
  cases p <;> cases x <;> cases y <;> decide
theorem disjoint_classical (i : Nat) (h : 691866 ≤ i) (h2 : i < 691895) :
    707018 ≤ i + 15152 ∧ i + 15152 < 707047 := by omega
theorem patch_separation : 115057819 < (115938925 : Nat) := by decide
theorem count_certificate :
    (312246 - 375 : Nat) = 311871 ∧
    (6716 + 1 : Nat) = 6717 ∧
    (80632 - 2 : Nat) = 80630 ∧
    (311871 + 6717 : Nat) = 318588 := by decide
#print axioms linear_debt
#print axioms shared_prefix
#print axioms phase_compose
#print axioms disjoint_classical
#print axioms patch_separation
#print axioms count_certificate
end JointAdjoint
