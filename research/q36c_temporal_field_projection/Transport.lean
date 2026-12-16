import Lean
set_option warningAsError true

-- Transposed transport through a CNOT and cancellation of a discarded output.
theorem adjointCX (a b u v : Bool) :
    Bool.xor (u && a) (v && Bool.xor b a) =
    Bool.xor ((Bool.xor u v) && a) (v && b) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem omittedHMR (m x d : Bool) :
    Bool.xor (m && Bool.xor x d) (m && d) = (m && x) := by
  cases m <;> cases x <;> cases d <;> decide

theorem projectedRankOne (a b z c : Bool) :
    Bool.xor ((a && b) && z) ((a && b) && c) =
    ((a && b) && Bool.xor z c) := by
  cases a <;> cases b <;> cases z <;> cases c <;> decide

theorem triangularSeed (s t a : Bool) :
    (Bool.xor s a = Bool.xor t a) → s = t := by
  cases s <;> cases t <;> cases a <;> decide

theorem hmrDebt (a b m : Bool) :
    Bool.xor (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem paidBudget : (57 + 59 + 59 + 198 + 198 : Nat) -
    (53 + 53 + 53 + 192 + 192) = 28 := by decide

#print axioms adjointCX
#print axioms omittedHMR
#print axioms projectedRankOne
#print axioms triangularSeed
#print axioms hmrDebt
#print axioms paidBudget
