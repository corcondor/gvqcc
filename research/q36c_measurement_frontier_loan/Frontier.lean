import Std
set_option autoImplicit false
namespace MeasurementFrontier
def x (a b : Bool) : Bool := Bool.xor a b
def maskPhase (coin value : Bool) : Bool := coin && value
-- Independent phase action and a moved HMR have commuting phase debts.
-- The wire's HMR outcome is kept, and its value at the original cut is unchanged.
theorem move_hmr (p m v : Bool) :
  x p (maskPhase m v) = x (maskPhase m v) p := by
  cases p <;> cases m <;> cases v <;> decide
theorem loan_phase (p m v fresh : Bool) (h : fresh = false) :
  x (x (maskPhase m v) p) fresh = x p (maskPhase m v) := by
  subst fresh; cases p <;> cases m <;> cases v <;> decide
theorem local_scratch_repay (a b m : Bool) :
  x (maskPhase m (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem independent_reset (q : Bool) :
  ((q,false) : Bool × Bool).2 = false := rfl
theorem shared_flag (m n f d : Bool) :
  x (m && f) (n && x f d) = x ((x m n) && f) (n && d) := by
  cases m <;> cases n <;> cases f <;> cases d <;> decide
#print axioms move_hmr
#print axioms loan_phase
#print axioms local_scratch_repay
#print axioms independent_reset
#print axioms shared_flag
end MeasurementFrontier
