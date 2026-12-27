import Std
set_option maxHeartbeats 0
namespace Capacity316k
-- Arithmetic consequence of an injective fixed coordinate contract.
-- The physical rank witness and the arbitrary-boundary premise are external.
theorem capacity (q clean : Nat) (h : 840 + 50 + clean ≤ q) :
    q = 900 → clean ≤ 10 := by omega
theorem capacity896 (q clean : Nat) (h : 840 + 50 + clean ≤ q) :
    q = 896 → clean ≤ 6 := by omega
theorem accumulation44 (q : Nat) (h : 840 + 50 + 10 + 44 ≤ q) :
    944 ≤ q := by omega
theorem early_hmr (a b c m n : Bool) :
    ((m && (a && b)) ^^ (m && a && b) ^^
      (n && ((a && b) && c)) ^^ (n && a && b && c)) = false := by
  cases a <;> cases b <;> cases c <;> cases m <;> cases n <;> rfl
theorem counts : 4026 * 6 = 24156 ∧ 636337 - 24156 = 612181 ∧
    4026 / 2 = 2013 := by decide
#print axioms capacity
#print axioms capacity896
#print axioms accumulation44
#print axioms early_hmr
#print axioms counts
end Capacity316k
