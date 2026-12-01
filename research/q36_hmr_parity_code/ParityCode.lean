import Std
set_option warningAsError true
namespace HMRParityCode

def bit (a : Bool) : Int := if a then 1 else 0
def x (a b : Bool) : Bool := a != b

-- Retain the parity coordinate when the two original outcomes coincide.
theorem equal_outcome_phase (a b m : Bool) :
    x (m && a) (m && b) = (m && x a b) := by
  cases a <;> cases b <;> cases m <;> decide

-- Opposite outcomes require an additional deterministic Z on b.
theorem opposite_outcome_phase (a b m : Bool) :
    x (m && a) ((!m) && b) = x (m && x a b) b := by
  cases a <;> cases b <;> cases m <;> decide

theorem parity_chart (a b : Bool) : x (x a b) b = a := by
  cases a <;> cases b <;> decide

theorem erase_affine_chart (b p q : Bool) (h : b = x p q) :
    x (x b p) q = false := by
  subst b
  cases p <;> cases q <;> decide

def paritySaving4 (a b c d : Int) : Int := b+c-a-d

theorem equal_parity_cost (a b c d k : Int)
    (h : 4*k < paritySaving4 a b c d) :
    2*(a+d)+4*k < a+b+c+d := by
  unfold paritySaving4 at h
  omega

theorem opposite_parity_cost (a b c d k : Int)
    (h : 4*k < -paritySaving4 a b c d) :
    2*(b+c)+4*k < a+b+c+d := by
  unfold paritySaving4 at h
  omega

theorem budget_not_one_paid : (3 : Nat) < 8 := by decide
#print axioms equal_outcome_phase
#print axioms opposite_outcome_phase
#print axioms parity_chart
#print axioms erase_affine_chart
#print axioms equal_parity_cost
#print axioms opposite_parity_cost
#print axioms budget_not_one_paid
end HMRParityCode
