import Std
set_option warningAsError true
namespace DeferredCoordinate
def x (a b : Bool) : Bool := a != b
theorem borrowed_clean_swap (a b : Bool) (h : b = false) :
    (b,a) = (false,a) := by subst b; rfl
theorem cnot_defect (a b da db : Bool) :
    x (x a da) (x b db) = x (x a b) (x da db) := by
  cases a <;> cases b <;> cases da <;> cases db <;> decide
theorem rank_one_gauge (a p f d : Bool) :
    x (x a (d && f)) (d && x p f) = x a (d && p) := by
  cases a <;> cases p <;> cases f <;> cases d <;> decide
theorem coherent_restore (p f : Bool) :
    x (x p f) f = p := by cases p <;> cases f <;> decide
theorem inactive_identity (a f : Bool) :
    x a (false && f) = a := by cases a <;> cases f <;> decide
theorem phase_debt (m a d : Bool) :
    x (m && x a d) (m && a) = (m && d) := by
  cases m <;> cases a <;> cases d <;> decide
theorem phase_repayment (p d : Bool) :
    x (x p d) d = p := by cases p <;> cases d <;> decide
theorem one_paid_branch_budget (c0 c1 : Nat) (h : c0+2<c1) :
    2*(c0+1)<c0+c1 := by omega
#print axioms borrowed_clean_swap
#print axioms cnot_defect
#print axioms rank_one_gauge
#print axioms coherent_restore
#print axioms inactive_identity
#print axioms phase_debt
#print axioms phase_repayment
#print axioms one_paid_branch_budget
end DeferredCoordinate
