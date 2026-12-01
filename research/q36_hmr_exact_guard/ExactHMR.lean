import Std
set_option warningAsError true
namespace ExactHMR

def x (a b : Bool) : Bool := a != b

theorem zero_hmr_phase (m : Bool) : (m && false) = false := by
  cases m <;> decide

theorem affine_reset (a b q : Bool) (h : q = x a b) :
    x (x q a) b = false := by
  subst q
  cases a <;> cases b <;> decide

theorem affine_reset_with_constant (a b c q : Bool) (h : q = x (x a b) c) :
    x (x (x q a) b) c = false := by
  subst q
  cases a <;> cases b <;> cases c <;> decide

theorem conditional_reset (g q p : Bool) (h : g = true → q = p) :
    x q (g && p) = (q && !g) := by
  cases g with
  | false => cases q <;> cases p <;> decide
  | true => have e := h rfl; subst q; cases p <;> decide

theorem measured_phase_distribution (m a b : Bool) :
    (m && x a b) = x (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide

theorem clean_measure_branch (q m correction : Bool) (h : correction = (m && q)) :
    x (m && q) correction = false := by
  subst correction
  cases q <;> cases m <;> decide

theorem branch_zero_cost (c0 c1 k : Nat) (h : c0 + 2*k < c1) :
    2*(c0+k) < c0+c1 := by omega

theorem branch_one_cost (c0 c1 k : Nat) (h : c1 + 2*k < c0) :
    2*(c1+k) < c0+c1 := by omega

#print axioms zero_hmr_phase
#print axioms affine_reset
#print axioms affine_reset_with_constant
#print axioms conditional_reset
#print axioms measured_phase_distribution
#print axioms clean_measure_branch
#print axioms branch_zero_cost
#print axioms branch_one_cost
end ExactHMR
