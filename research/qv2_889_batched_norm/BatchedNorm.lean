import Std
set_option warningAsError true
namespace BatchedNorm
def x (a b : Bool) : Bool := a != b
theorem fanout_adjoint (a b m n : Bool) :
    x (m && a) (n && x b a) = x (x m n && a) (n && b) := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide
theorem product_debt (m a b : Bool) :
    x (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem two_debts (m n a b : Bool) :
    x (m && a && b) (n && a && b) = (x m n && a && b) := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide
theorem target_adjoint (m a b t : Bool) :
    x (m && x t (a && b)) (m && t) = (m && a && b) := by
  cases m <;> cases a <;> cases b <;> cases t <;> decide
theorem source_preserved {A B : Type} (n : A) (f : A → B) (n' : A) (h : n' = n) :
    f n' = f n := by rw [h]
theorem costs : 118-103 = (15:Nat) ∧ 118-97 = (21:Nat) ∧ 118-94 = (24:Nat) := by decide
theorem widths : 36+18 = (54:Nat) ∧ 36+21 = (57:Nat) ∧ 36+24 = (60:Nat) := by decide
#print axioms fanout_adjoint
#print axioms product_debt
#print axioms two_debts
#print axioms target_adjoint
#print axioms source_preserved
#print axioms costs
#print axioms widths
end BatchedNorm
